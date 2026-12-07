// 固定大小的 C++ 原生线程池（FIFO），以及用于背压的计数信号量。
#pragma once

#include <condition_variable>
#include <deque>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

namespace f2v {

class ThreadPool {
public:
    explicit ThreadPool(int n) {
        for (int i = 0; i < n; ++i) workers_.emplace_back([this, i] { run(i); });
    }
    ~ThreadPool() {
        {
            std::lock_guard<std::mutex> lk(mu_);
            stop_ = true;
        }
        cv_.notify_all();
        for (auto& t : workers_) t.join();
    }
    int size() const { return int(workers_.size()); }
    // 任务参数为工作线程序号，便于使用线程私有资源
    void submit(std::function<void(int)> f) {
        {
            std::lock_guard<std::mutex> lk(mu_);
            q_.push_back(std::move(f));
            ++pending_;
        }
        cv_.notify_one();
    }
    void wait_idle() {
        std::unique_lock<std::mutex> lk(mu_);
        idle_cv_.wait(lk, [this] { return pending_ == 0; });
    }

private:
    void run(int id) {
        while (true) {
            std::function<void(int)> f;
            {
                std::unique_lock<std::mutex> lk(mu_);
                cv_.wait(lk, [this] { return stop_ || !q_.empty(); });
                if (q_.empty()) return;
                f = std::move(q_.front());
                q_.pop_front();
            }
            f(id);
            {
                std::lock_guard<std::mutex> lk(mu_);
                if (--pending_ == 0) idle_cv_.notify_all();
            }
        }
    }
    std::vector<std::thread> workers_;
    std::deque<std::function<void(int)>> q_;
    std::mutex mu_;
    std::condition_variable cv_, idle_cv_;
    size_t pending_ = 0;
    bool stop_ = false;
};

class Semaphore {
public:
    explicit Semaphore(long n) : n_(n) {}
    void acquire(long k = 1) {
        std::unique_lock<std::mutex> lk(mu_);
        cv_.wait(lk, [&] { return n_ >= k; });
        n_ -= k;
    }
    void release(long k = 1) {
        {
            std::lock_guard<std::mutex> lk(mu_);
            n_ += k;
        }
        cv_.notify_all();
    }

private:
    std::mutex mu_;
    std::condition_variable cv_;
    long n_;
};

}  // namespace f2v
