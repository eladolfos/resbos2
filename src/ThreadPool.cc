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
