#pragma once

#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <algorithm>
#include <regex>
#include <cmath>
#include <stdexcept>

// 必要な外部ヘッダ (RECORD_LENGTH などのマクロ用)
#include "anaConf.h"


// ====================================================================
// 構造体・Enum定義
// ====================================================================
enum RIDF_CID {
    RIDF_EF_BLOCK = 0,
    RIDF_EA_BLOCK = 1,
    RIDF_EAEF_BLOCK = 2,
    RIDF_EVENT = 3,
    RIDF_SEGMENT = 4,
    RIDF_COMMENT = 5,
    RIDF_EVENT_TS = 6,
    RIDF_BLOCK_NUMBER = 8,
    RIDF_END_BLOCK = 9,
    RIDF_SCALER = 11,
    RIDF_NCSCALER = 11,
    RIDF_CSCALER = 12,
    RIDF_NCSCALER32 = 13,
    RIDF_TIMESTAMP = 16,
    RIDF_STATUS = 21,
};

typedef struct {
    char name[100];
    char num[100];
    char start[20];
    char stop[20];
    char date[60];
    char comment[200];
} RunInfo;

typedef struct {
    char Revision;
    char Device;
    char FP;
    char Detector;
    char Module;
} SegID;

// ====================================================================
// CalibPar クラス
// ====================================================================
class CalibPar {
public:
    CalibPar(const std::string &_file, bool _optimize = false) {
        std::ifstream ifs(_file.c_str());
        if(!ifs.good()) return;
        
        int board, ch;
        double par0, par1;
        int board_max = 5;
        int ch_max = 15;
        
        while(ifs >> board >> ch >> par1 >> par0) {
            fParameters.push_back(std::make_pair(Address(board, ch), std::make_pair(par0, par1)));
            if(board > board_max) board_max = board;
            if(ch > ch_max) ch_max = ch;
        }

        if(_optimize) {
            fParameterArray = std::vector<std::vector<par_type>>(board_max + 1);
            for(auto &b : fParameterArray) {
                b.resize(ch_max + 1, std::make_pair(0, 0));
            }

            for(int iBoard = 0; iBoard < board_max + 1; ++iBoard) {
                for(int iCh = 0; iCh < ch_max + 1; ++iCh) {
                    try {
                        auto par = GetPar(iBoard, iCh);
                        fParameterArray.at(iBoard).at(iCh) = par;
                    } catch(...) {
                        continue;
                    }
                }
            }
            fIsOptimized = true;
        } 
    }
  
    using par_type = std::pair<double,double>;
    
    par_type GetPar(int _board_id, int _ch) const {
        if(fIsOptimized) {
            try {
                return fParameterArray.at(_board_id).at(_ch);
            } catch(...) {
                throw std::out_of_range("Invalid access to CalibPar optimized : board = " + std::to_string(_board_id) + " ch = " + std::to_string(_ch));
            }
        } else {
            auto it = std::find_if(fParameters.begin(), fParameters.end(),
            [&](const std::pair<Address, par_type> &_par)->bool{
                return _par.first == Address(_board_id, _ch);
            });
            if(it != fParameters.end()) {
                return it->second;
            }
            throw std::out_of_range("Invalid access to CalibPar : board = " + std::to_string(_board_id) + " ch = " + std::to_string(_ch));
        }
    }
  
    struct Address {
        Address() : fBoard(-1), fCh(-1) {}
        Address(int _fBoard, int _fCh) : fBoard(_fBoard), fCh(_fCh) {}
        bool operator==(Address _rhs) const {
            return fBoard == _rhs.fBoard && fCh == _rhs.fCh;
        }
        int fBoard, fCh;
    };
  
    bool IsOptimized() const { return fIsOptimized; }
  
private:
    std::vector<std::pair<Address, par_type>> fParameters;
    bool fIsOptimized = false;
    std::vector<std::vector<par_type>> fParameterArray;
};

// ====================================================================
// ユーティリティ関数群 (ヘッダ実装のため inline を付与)
// ====================================================================
inline double GetSlope(const CalibPar& _par, int _iBoard, int _iCh) {
    return _par.GetPar(_iBoard, _iCh).first;
}

inline double GetInterSection(const CalibPar& _par, int _iBoard, int _iCh) {
    return _par.GetPar(_iBoard, _iCh).second;
}

inline std::string GetParameterFileForRunNo(int /*_run_no*/) { return "param/energy/FADC.prm"; }
inline std::string GetParameterFile2ForRunNo(int /*_run_no*/) { return "param/energy/MADC.prm"; }
inline std::string GetParameterFile3ForRunNo(int /*_run_no*/) { return "param/energy/FADCcor.prm"; }

inline int ExtractRunNo(const std::string& _ridf_path) {
    std::string obj_str = _ridf_path;
    std::smatch smatch;
    std::regex_search(obj_str, smatch, std::regex("\\d{4}.ridf$"));
    if(smatch.size() == 0) {
        throw std::runtime_error("ExtractRunNo(): NO pattern found. - > " + _ridf_path);
    } else if (smatch.size() == 1) {
        std::string run_no = smatch[0].str().substr(0,4);
        return std::stoi(run_no);
    } else {
        throw std::runtime_error("ExtractRunNo(): Multiple hit. " + _ridf_path);
    }
}

#ifdef USE_FADC
inline std::vector<double> trapezoidal(const std::vector<double> &wave, int L, int G) {
    std::vector<double> ret;
    int length = RECORD_LENGTH; // DAQDecoder.h に依存
    for (int j = 0, n = length - (2*L+G); j < n; j++) {
        float tmp = 0;
        for (int k = 0; k < L; k++) tmp += static_cast<float>(wave[j+k]) * (-1/static_cast<float>(L));
        for (int k = 0; k < G; k++) tmp += wave[j+k+G] * 0;
        for (int k = 0; k < L; k++) tmp += static_cast<float>(wave[j+k+G+L]) * (1/static_cast<float>(L));
        ret.push_back(tmp);
    }
    return ret;
}
#endif
