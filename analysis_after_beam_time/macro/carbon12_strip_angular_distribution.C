// .x macro/carbon12_strip_angular_distribution.C+("rootfile/event0178.root")
// One point per Junction segment/channel. Uses the same dead mask as the angular macro.
// A shared particle contributes 0.5 to each strip. Errors are sqrt(sum(weight^2)).
// X is the mean reconstructed angle. Angular RMS is retained in the table and saved data graphs.
// Display graphs hide horizontal errors; vertical statistical errors remain.
// Both states share each log-Y panel: blue=gs, red=4.44; marker shape identifies the segment.
#include "carbon12_angular_distribution.C"
#include <TLegend.h>
#include <limits>

namespace strip_angles {
struct Bin {
    double count=0, variance=0;
    double theta_sum[2]{}, theta2_sum[2]{};
    double omega[2]{}, geometric_sum[2]{}, geometric2_sum[2]{};
};
}

void carbon12_strip_angular_distribution(const char* input_file="rootfile/event0178.root",
                                        const char* output_prefix="")
{
    namespace fs=std::filesystem;
    strip_angles::Bin bins[2][4][16]{}; // State, Junction segment, channel.
    const double ex[2]={0,4.44};
    const double pi=std::acos(-1.0);
    const double low=carbon12_angles::angle_min_deg, high=carbon12_angles::angle_max_deg;

    // Precompute the smooth Lab-to-CM solid-angle Jacobian at 0.01-degree intervals.
    constexpr int grid=2000;
    double jacobian[2][grid+1]{},cm_lookup[2][grid+1]{};
    for(int state=0;state<2;++state) {
        for(int i=0;i<=grid;++i) {
            const double theta=low+(high-low)*i/grid;
            const double h=0.0001;
            const double cm_low=carbon12_angles::cm_angle(theta-h,ex[state])*pi/180;
            const double cm_high=carbon12_angles::cm_angle(theta+h,ex[state])*pi/180;
            jacobian[state][i]=(std::cos(cm_low)-std::cos(cm_high))
                /(std::cos((theta-h)*pi/180)-std::cos((theta+h)*pi/180));
            cm_lookup[state][i]=carbon12_angles::cm_angle(theta,ex[state]);
        }
    }
    auto interpolate=[&](const double* values,double theta) {
        const double position=(theta-low)/(high-low)*grid;
        const int i=std::clamp(static_cast<int>(position),0,grid-1);
        return values[i]+(values[i+1]-values[i])*(position-i);
    };

    // Integrate each live pixel's geometric solid angle over detector-plane cells.
    constexpr double cell_mm=0.08;
    const double inner=ana::detail::inner_radius,outer=ana::detail::outer_radius;
    const double z=ana::carbon12::detector_z_mm,pitch=(outer-inner)/16;
    const int cells=std::lround(2*outer/cell_mm);
    for(int ix=0;ix<cells;++ix) {
        const double x=-outer+(ix+.5)*cell_mm;
        for(int iy=0;iy<cells;++iy) {
            const double y=-outer+(iy+.5)*cell_mm;
            const double radius=std::hypot(x,y);
            if(radius<inner || radius>=outer)continue;
            const int channel=static_cast<int>((radius-inner)/pitch);
            double phi=std::atan2(y,x)-pi/2;
            if(phi<0)phi+=2*pi;
            const int ohmic=std::min(15,static_cast<int>(phi*16/(2*pi)));
            const int segment=ohmic/4+1;
            if(carbon12_angles::is_dead(segment,channel) || carbon12_angles::is_dead(5,ohmic))continue;
            const double rho=std::hypot(-x+ana::carbon12::detector_x_mm,y+ana::carbon12::detector_y_mm);
            const double theta=std::atan2(rho,z)*180/pi;
            if(theta<low || theta>high)continue;
            const double omega=z*cell_mm*cell_mm/std::pow(rho*rho+z*z,1.5);
            for(int state=0;state<2;++state) {
                auto& bin=bins[state][segment-1][channel];
                const double angle[2]={theta,interpolate(cm_lookup[state],theta)};
                const double area[2]={omega,omega*interpolate(jacobian[state],theta)};
                for(int frame=0;frame<2;++frame) {
                    bin.omega[frame]+=area[frame];
                    bin.geometric_sum[frame]+=angle[frame]*area[frame];
                    bin.geometric2_sum[frame]+=angle[frame]*angle[frame]*area[frame];
                }
            }
        }
    }

    const fs::path source(input_file);
    const std::string prefix=*output_prefix ? output_prefix
        : (source.parent_path()/(source.stem().string()+"_strip_angular_distribution")).string();
    TFile input(input_file);
    auto* tree=input.Get<TTree>("tree");
    if(input.IsZombie() || !tree)throw std::runtime_error("Missing input tree");
    std::vector<double>* theta=nullptr;
    std::vector<bool> *gs=nullptr,*excited=nullptr;
    std::vector<int> *segment=nullptr,*channel=nullptr,*junction=nullptr,*neighbor=nullptr,*ohmic=nullptr,*ohmic_neighbor=nullptr;
    tree->SetBranchStatus("*",false);
    for(auto name:{"theta_deg_si","kinema_gate_gs_si","kinema_gate_4p44_si","seg_si","ch_si",
                   "junction_index_si","junction_neighbor_index_si","ohmic_index_si"}) {
        if(!tree->GetBranch(name))throw std::runtime_error(std::string("Missing branch: ")+name);
        tree->SetBranchStatus(name,true);
    }
    tree->SetBranchAddress("theta_deg_si",&theta);
    tree->SetBranchAddress("kinema_gate_gs_si",&gs);
    tree->SetBranchAddress("kinema_gate_4p44_si",&excited);
    tree->SetBranchAddress("seg_si",&segment);
    tree->SetBranchAddress("ch_si",&channel);
    tree->SetBranchAddress("junction_index_si",&junction);
    tree->SetBranchAddress("junction_neighbor_index_si",&neighbor);
    tree->SetBranchAddress("ohmic_index_si",&ohmic);
    if(tree->GetBranch("ohmic_neighbor_index_si")) {
        tree->SetBranchStatus("ohmic_neighbor_index_si",true);
        tree->SetBranchAddress("ohmic_neighbor_index_si",&ohmic_neighbor);
    }
    double total[2]{};
    const Long64_t event_count=tree->GetEntries();
    for(Long64_t event=0;event<event_count;++event) {
        if(event % 10000000 == 0)
            std::cout << "Reading events: " << event << "/" << event_count << std::endl;
        if(tree->GetEntry(event)<=0)throw std::runtime_error("Cannot read event");
        if(theta->size()!=gs->size() || theta->size()!=excited->size() || theta->size()!=junction->size()
            || theta->size()!=neighbor->size() || theta->size()!=ohmic->size())
            throw std::runtime_error("Particle vector sizes differ");
        for(size_t particle=0;particle<theta->size();++particle) {
            const double angle=theta->at(particle);
            if(!std::isfinite(angle) || angle<low || angle>high)continue;
            const int j=junction->at(particle),n=neighbor->at(particle),o=ohmic->at(particle);
            auto dead=[&](int hit) {
                return hit>=0 && carbon12_angles::is_dead(segment->at(hit),channel->at(hit));
            };
            if(dead(j) || dead(n) || dead(o) || (ohmic_neighbor && dead(ohmic_neighbor->at(particle))))continue;
            const bool accepted[2]={gs->at(particle),excited->at(particle)};
            for(int state=0;state<2;++state) {
                if(!accepted[state])continue;
                ++total[state];
                const double angles[2]={angle,carbon12_angles::cm_angle(angle,ex[state])};
                for(int hit:{j,n}) {
                    if(hit<0)continue;
                    auto& bin=bins[state][segment->at(hit)-1][channel->at(hit)];
                    const double weight=n<0 ? 1.0 : 0.5;
                    bin.count+=weight;
                    bin.variance+=weight*weight;
                    for(int frame=0;frame<2;++frame) {
                        bin.theta_sum[frame]+=weight*angles[frame];
                        bin.theta2_sum[frame]+=weight*angles[frame]*angles[frame];
                    }
                }
            }
        }
    }
    input.Close();
    if(!fs::path(prefix).parent_path().empty())fs::create_directories(fs::path(prefix).parent_path());
    std::ofstream table(prefix+".txt");
    if(!table)throw std::runtime_error("Cannot create strip count table");
    table<<"# Same dead mask as carbon12_angular_distribution.C. X errors are angle RMS.\n"
         <<"# Shared hits contribute 0.5 to both strips; their point errors are correlated.\n"
         <<"state\tsegment\tchannel\tcount\tcount_error\ttheta_lab\trms_lab\tomega_lab"
         <<"\ttheta_cm\trms_cm\tomega_cm\n"<<std::setprecision(12);
    const char* states[2]={"gs","4p44"};
    const char* labels[2]={"g.s.","4.44 MeV"};
    const int colors[2]={kBlue+1,kRed+1};
    TGraphErrors* graphs[2][2][2][4]{}; // Normalization, state, frame, segment.
    for(int mode=0;mode<2;++mode) {
        for(int state=0;state<2;++state) {
            for(int frame=0;frame<2;++frame) {
                for(int seg=0;seg<4;++seg) {
                    auto* graph=new TGraphErrors;
                    graphs[mode][state][frame][seg]=graph;
                    graph->SetName(Form("g_%s_%s_seg%d%s",states[state],frame==0?"lab":"cm",seg+1,mode==0?"":"_per_sr"));
                    graph->SetMarkerColor(colors[state]);
                    graph->SetLineColor(colors[state]);
                    graph->SetMarkerStyle(20+seg);
                    for(int ch=0;ch<16;++ch) {
                        const auto& bin=bins[state][seg][ch];
                        if(bin.omega[frame]<=0)continue; // Dead or outside the selected angles.
                        const double x=bin.count>0 ? bin.theta_sum[frame]/bin.count
                            : bin.geometric_sum[frame]/bin.omega[frame];
                        const double second=bin.count>0 ? bin.theta2_sum[frame]/bin.count
                            : bin.geometric2_sum[frame]/bin.omega[frame];
                        const double rms=std::sqrt(std::max(0.,second-x*x));
                        const double scale=mode==0 ? 1 : 1/bin.omega[frame];
                        const int point=graph->GetN();
                        graph->SetPoint(point,x,bin.count*scale);
                        graph->SetPointError(point,rms,std::sqrt(bin.variance)*scale);
                        if(mode==0 && frame==0) {
                            const double cm=bin.count>0 ? bin.theta_sum[1]/bin.count : bin.geometric_sum[1]/bin.omega[1];
                            const double cm2=bin.count>0 ? bin.theta2_sum[1]/bin.count : bin.geometric2_sum[1]/bin.omega[1];
                            table<<states[state]<<'\t'<<seg+1<<'\t'<<ch<<'\t'<<bin.count<<'\t'<<std::sqrt(bin.variance)
                                 <<'\t'<<x<<'\t'<<rms<<'\t'<<bin.omega[0]<<'\t'<<cm
                                 <<'\t'<<std::sqrt(std::max(0.,cm2-cm*cm))<<'\t'<<bin.omega[1]<<'\n';
                        }
                    }
                }
            }
        }
    }
    TCanvas* canvases[2]{};
    for (int mode = 0; mode < 2; ++mode) {
        auto* canvas = new TCanvas(Form("c_strip_angles_%s_%d", source.stem().c_str(), mode),
                                   "Per-strip angular distributions, log Y", 1400, 600);
        canvases[mode] = canvas;
        canvas->Divide(2, 1);
        for (int frame = 0; frame < 2; ++frame) {
            auto* pad = canvas->cd(frame + 1);
            pad->SetLogy();
            pad->SetLeftMargin(0.13);
            pad->SetRightMargin(0.26);
            TGraphErrors* views[2][4]{};
            TGraphErrors* first = nullptr;
            double xmax = 0;
            double ymax = 0;
            double ymin = std::numeric_limits<double>::infinity();
            auto* legend = new TLegend(0.76, 0.57, 0.995, 0.89);
            legend->SetTextSize(0.026);
            for (int state = 0; state < 2; ++state) {
                for (int seg = 0; seg < 4; ++seg) {
                    const auto* graph = graphs[mode][state][frame][seg];
                    auto* view = new TGraphErrors;
                    views[state][seg] = view;
                    view->SetName((std::string(graph->GetName()) + "_log_view").c_str());
                    view->SetMarkerColor(colors[state]);
                    view->SetLineColor(colors[state]);
                    view->SetMarkerStyle(20 + seg);
                    // Preserve zero counts in saved graphs/tables, but omit them on log Y.
                    for (int point = 0; point < graph->GetN(); ++point) {
                        const double y = graph->GetPointY(point);
                        if (y <= 0) continue;
                        const int next = view->GetN();
                        view->SetPoint(next, graph->GetPointX(point), y);
                        view->SetPointError(next, 0.0, graph->GetErrorY(point));
                        xmax = std::max(xmax, graph->GetPointX(point) + graph->GetErrorX(point));
                        ymax = std::max(ymax, y + graph->GetErrorY(point));
                        ymin = std::min(ymin, y);
                    }
                    if (view->GetN() == 0) continue;
                    if (!first) first = view;
                    legend->AddEntry(view, Form("%s Seg%d", labels[state], seg + 1), "p");
                }
            }
            if (!first) continue;
            first->SetTitle(Form("^{12}C g.s. and 4.44 MeV;#theta_{%s} [deg];%s",
                                 frame == 0 ? "lab" : "cm",
                                 mode == 0 ? "Weighted particles per strip" : "Particles / sr"));
            first->SetMinimum(0.5 * ymin);
            first->SetMaximum(2.0 * ymax);
            first->Draw("AP");
            first->GetXaxis()->SetLimits(frame == 0 ? low - 1
                : carbon12_angles::cm_angle(low, 0) - 1, xmax + 1);
            for (const auto& state : views) {
                for (auto* view : state) {
                    if (view != first && view->GetN() > 0) view->Draw("P SAME");
                }
            }
            legend->Draw();
        }
        canvas->Update();
        canvas->SaveAs((prefix + (mode == 0 ? ".png" : "_per_sr.png")).c_str());
    }
    table.close();
    TFile output((prefix+".root").c_str(),"RECREATE");
    for(const auto& mode:graphs)
        for(const auto& state:mode)
            for(const auto& frame:state)
                for(auto* graph:frame)graph->Write();
    for(auto* canvas:canvases)canvas->Write();
    TNamed("interpretation","Per-strip, dead-masked geometry; shared particles split 0.5/0.5; errors sqrt(sumw2); x errors angular RMS; no efficiency correction").Write();
    output.Close();
    std::cout<<"Selected particles: gs="<<total[0]<<", 4.44="<<total[1]<<"\nSaved "<<prefix<<".root/.txt/.png and _per_sr.png\n";
}
