#include "ThreadPool.hh"
#include <iostream>

ThreadPool::~ThreadPool() {
    {
        std::unique_lock<std::mutex> lock(queueMutex);
        stop = true;
    }

    condition.notify_all();
    // Join the threads
    for(size_t i = 0; i < workers.size(); i++) 
        workers[i].join();
}

// Wait and process futures in the order they complete
void WaitAll(std::vector<std::future<void>> futures) {
    size_t cur = 0;
    size_t running = futures.size();

    while(running > 1) { //poll vector of futures for one that is ready
        std::future<void> &f = futures[cur];

        auto status = f.wait_for(std::chrono::milliseconds(10));
        if(status == std::future_status::ready) {
            f.get();

            running--;
            futures.erase(futures.begin()+cur);
        }

        cur++; if(cur >= running) cur = 0;
    }

    futures[0].get(); //must wait for the last one
}
