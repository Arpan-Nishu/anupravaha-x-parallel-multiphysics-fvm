#pragma once

#include <atomic>
#include <functional>
#include <thread>
#include <vector>

#include "anupravaha/mesh.hpp"

namespace anupravaha {

// C++20 Lock-Free Atomic Sense-Reversing Spin-Yield Worker Pool (< 1 us dispatch latency)
class ThreadPool {
public:
    explicit ThreadPool(int num_threads = 1);
    ~ThreadPool();

    ThreadPool(const ThreadPool&) = delete;
    ThreadPool& operator=(const ThreadPool&) = delete;

    int num_threads() const { return num_threads_; }

    void parallel_for_chunked(int n, const std::function<void(int, int, int)>& chunk_fn);

    template <typename Func>
    void parallel_for(int n, const Func& fn) {
        if (num_threads_ <= 1 || n < 1024) {
            for (int i = 0; i < n; ++i) fn(i);
            return;
        }
        parallel_for_chunked(n, [&](int /*tid*/, int begin, int end) {
            for (int i = begin; i < end; ++i) fn(i);
        });
    }

    template <typename Func>
    double parallel_reduce_sum(int n, const Func& fn) {
        if (num_threads_ <= 1 || n < 1024) {
            double s = 0.0;
            for (int i = 0; i < n; ++i) s += fn(i);
            return s;
        }
        std::vector<double> partial(static_cast<size_t>(num_threads_), 0.0);
        parallel_for_chunked(n, [&](int tid, int begin, int end) {
            double loc = 0.0;
            for (int i = begin; i < end; ++i) loc += fn(i);
            partial[static_cast<size_t>(tid)] = loc;
        });
        double total = 0.0;
        for (double v : partial) total += v;
        return total;
    }

private:
    int num_threads_{1};
    std::vector<std::thread> workers_;
    std::atomic<bool> stop_{false};
    std::atomic<int> epoch_{0};
    std::atomic<int> pending_workers_{0};
    int task_n_{0};
    const std::function<void(int, int, int)>* task_ptr_{nullptr};
};

struct Subdomain {
    int part_id{0};
    std::vector<int> owned_cells;
    std::vector<int> halo_global_cells;
    std::vector<int> halo_owner_part;
    std::vector<int> halo_owner_local;
};

class DomainPartition {
public:
    int num_parts{1};
    int edge_cuts{0};
    std::vector<int> cell_to_part;
    std::vector<int> cell_to_local;
    std::vector<Subdomain> subdomains;

    static DomainPartition build_2d_partition(const HybridMesh& mesh, int num_parts);

    std::vector<std::vector<double>> extract_local_with_halos(
        const std::vector<double>& global_field) const;

    void exchange_halos(std::vector<std::vector<double>>& local_buffers) const;
};

}  // namespace anupravaha
