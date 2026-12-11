#pragma once

#include <THttpEngine.h>
#include <THttpServer.h>

#include <chrono>
#include <future>
#include <vector>

namespace ana {

class OnlineHttpServer : public THttpServer {
public:
    using THttpServer::THttpServer;

    ~OnlineHttpServer() override
    {
        SetTimer(0);
        // Detach engines before processing requests concurrently with their shutdown.
        // Civetweb stops accepting connections and waits for its workers in its destructor.
        std::vector<THttpEngine*> engines;
        while (auto* engine = static_cast<THttpEngine*>(fEngines.First())) {
            fEngines.Remove(engine);
            engines.push_back(engine);
        }
        auto stopped = std::async(std::launch::async, [engines] {
            for (auto* engine : engines) delete engine;
        });
        // Workers may be waiting for ExecuteHttp to be serviced by the ROOT thread.
        while (stopped.wait_for(std::chrono::milliseconds(10)) != std::future_status::ready) {
            ProcessRequests();
        }
        stopped.get();
        ProcessRequests();
    }
};

} // namespace ana
