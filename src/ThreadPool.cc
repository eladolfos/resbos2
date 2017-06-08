#include "ThreadPool.hh"
#include <iostream>
#include <algorithm>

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

void ThreadPool::GetIDs() {
    for(int i = 0; i < workers.size(); i++) {
        ids.push_back(workers[i].get_id());
    }
}

// Wait and process futures in the order they complete
void WaitAll(std::vector<std::shared_future<void>> futures) {
    size_t cur = 0;
    size_t running = futures.size();

    while(running > 1) { //poll vector of futures for one that is ready
        std::shared_future<void> &f = futures[cur];

        auto status = f.wait_for(std::chrono::milliseconds(10));
        if(status == std::future_status::ready) {
            f.get();

            running--;
            futures.erase(futures.begin()+cur);
            std::cout << futures.size() << std::endl;
        }

        cur++; if(cur >= running) cur = 0;
    }

    futures[0].get(); //must wait for the last one
}
