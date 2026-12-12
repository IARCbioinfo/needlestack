// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <atomic>
#include <condition_variable>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

namespace ns {
// A barrier separates decoding, fitting and ordered output. Workers only
// write to their own sample or interval, and the calling thread joins in.
class Workers {
    std::mutex mutex;
    std::condition_variable start, done;
    std::vector<std::thread> threads;
    std::function<void(size_t)> job;
    std::atomic<size_t> next{0};
    size_t count = 0, generation = 0, active = 0;
    bool stop = false;
    std::exception_ptr failure;

    void run() {
        try {
            for (;;) {
                size_t i = next.fetch_add(1, std::memory_order_relaxed);
                if (i >= count) break;
                job(i);
            }
        } catch (...) {
            std::lock_guard lock(mutex);
            if (!failure) failure = std::current_exception();
            next = count;
        }
    }
    void worker() {
        std::unique_lock lock(mutex);
        size_t seen = 0;
        for (;;) {
            start.wait(lock, [&] { return stop || generation != seen; });
            if (stop) return;
            seen = generation;
            lock.unlock();
            run();
            lock.lock();
            if (--active == 0) done.notify_one();
        }
    }
    void join() {
        {
            std::lock_guard lock(mutex);
            stop = true;
        }
        start.notify_all();
        for (auto& t : threads) t.join();
    }

  public:
    explicit Workers(int n) {
        try {
            for (int i = 1; i < n; ++i) threads.emplace_back([this] { worker(); });
        } catch (...) {
            join();
            throw;
        }
    }
    ~Workers() { join(); }
    template <class F> void each(size_t size, F f) {
        if (threads.empty() || size < 2) {
            for (size_t i = 0; i < size; ++i) f(i);
            return;
        }
        {
            std::lock_guard lock(mutex);
            count = size;
            job = f;
            next = 0;
            failure = nullptr;
            active = threads.size();
            ++generation;
        }
        start.notify_all();
        run();
        std::unique_lock lock(mutex);
        done.wait(lock, [&] { return !active; });
        job = {};
        if (failure) std::rethrow_exception(failure);
    }
};
} // namespace ns
