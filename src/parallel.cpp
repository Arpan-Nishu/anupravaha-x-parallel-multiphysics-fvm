#include "anupravaha/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <unordered_map>

namespace anupravaha {

ThreadPool::ThreadPool(int num_threads) : num_threads_(std::max(1, num_threads)) {
    if (num_threads_ <= 1) return;
    workers_.reserve(static_cast<size_t>(num_threads_ - 1));
    for (int t = 1; t < num_threads_; ++t) {
        workers_.emplace_back([this, t]() {
            int local_epoch = 0;
            while (true) {
                std::function<void(int, int, int)> task;
                int n = 0;
                {
                    std::unique_lock<std::mutex> lk(mtx_);
                    cv_start_.wait(lk, [&]() { return stop_ || epoch_ > local_epoch; });
                    if (stop_) return;
                    local_epoch = epoch_;
                    task = current_task_;
                    n = task_n_;
                }

                int chunk = (n + num_threads_ - 1) / num_threads_;
                int begin = std::min(n, t * chunk);
                int end = std::min(n, begin + chunk);
                if (begin < end) {
                    task(t, begin, end);
                }

                {
                    std::lock_guard<std::mutex> lk(mtx_);
                    --active_workers_;
                    if (active_workers_ == 0) {
                        cv_done_.notify_one();
                    }
                }
            }
        });
    }
}

ThreadPool::~ThreadPool() {
    if (num_threads_ <= 1) return;
    {
        std::lock_guard<std::mutex> lk(mtx_);
        stop_ = true;
    }
    cv_start_.notify_all();
    for (auto& w : workers_) {
        if (w.joinable()) w.join();
    }
}

void ThreadPool::parallel_for_chunked(int n,
                                      const std::function<void(int, int, int)>& chunk_fn) {
    if (num_threads_ <= 1 || n <= 0) {
        if (n > 0) chunk_fn(0, 0, n);
        return;
    }
    {
        std::lock_guard<std::mutex> lk(mtx_);
        current_task_ = chunk_fn;
        task_n_ = n;
        active_workers_ = num_threads_ - 1;
        ++epoch_;
    }
    cv_start_.notify_all();

    // Master thread executes chunk 0
    int chunk = (n + num_threads_ - 1) / num_threads_;
    int end0 = std::min(n, chunk);
    if (0 < end0) {
        chunk_fn(0, 0, end0);
    }

    std::unique_lock<std::mutex> lk(mtx_);
    cv_done_.wait(lk, [&]() { return active_workers_ == 0; });
}

namespace {

void rcb_split(const HybridMesh& mesh, std::vector<int>& cell_ids, int begin, int end,
               int part_offset, int parts_count, std::vector<int>& cell_to_part, int depth) {
    if (parts_count <= 1) {
        for (int i = begin; i < end; ++i) {
            cell_to_part[static_cast<size_t>(cell_ids[static_cast<size_t>(i)])] = part_offset;
        }
        return;
    }
    bool split_x = (depth % 2 == 0);
    std::sort(cell_ids.begin() + begin, cell_ids.begin() + end, [&](int a, int b) {
        return split_x ? (mesh.cells[static_cast<size_t>(a)].centroid.x <
                          mesh.cells[static_cast<size_t>(b)].centroid.x)
                       : (mesh.cells[static_cast<size_t>(a)].centroid.y <
                          mesh.cells[static_cast<size_t>(b)].centroid.y);
    });
    int left_parts = parts_count / 2;
    int right_parts = parts_count - left_parts;
    int mid = begin + static_cast<int>((static_cast<long long>(end - begin) * left_parts) /
                                       parts_count);
    rcb_split(mesh, cell_ids, begin, mid, part_offset, left_parts, cell_to_part, depth + 1);
    rcb_split(mesh, cell_ids, mid, end, part_offset + left_parts, right_parts, cell_to_part,
              depth + 1);
}

}  // namespace

DomainPartition DomainPartition::build_2d_partition(const HybridMesh& mesh, int num_parts) {
    DomainPartition dp;
    dp.num_parts = std::max(1, num_parts);
    const int nc = static_cast<int>(mesh.cells.size());
    dp.cell_to_part.assign(static_cast<size_t>(nc), 0);
    dp.cell_to_local.assign(static_cast<size_t>(nc), 0);
    dp.subdomains.resize(static_cast<size_t>(dp.num_parts));

    std::vector<int> ids(static_cast<size_t>(nc));
    std::iota(ids.begin(), ids.end(), 0);
    rcb_split(mesh, ids, 0, nc, 0, dp.num_parts, dp.cell_to_part, 0);

    for (int p = 0; p < dp.num_parts; ++p) {
        dp.subdomains[static_cast<size_t>(p)].part_id = p;
    }
    for (int c = 0; c < nc; ++c) {
        int p = dp.cell_to_part[static_cast<size_t>(c)];
        dp.cell_to_local[static_cast<size_t>(c)] =
            static_cast<int>(dp.subdomains[static_cast<size_t>(p)].owned_cells.size());
        dp.subdomains[static_cast<size_t>(p)].owned_cells.push_back(c);
    }

    std::vector<std::unordered_map<int, int>> halo_maps(static_cast<size_t>(dp.num_parts));
    dp.edge_cuts = 0;
    for (const auto& f : mesh.faces) {
        if (f.is_boundary) continue;
        int pP = dp.cell_to_part[static_cast<size_t>(f.owner)];
        int pN = dp.cell_to_part[static_cast<size_t>(f.neighbor)];
        if (pP != pN) {
            ++dp.edge_cuts;
            if (halo_maps[static_cast<size_t>(pP)].find(f.neighbor) ==
                halo_maps[static_cast<size_t>(pP)].end()) {
                int idx = static_cast<int>(
                    dp.subdomains[static_cast<size_t>(pP)].halo_global_cells.size());
                halo_maps[static_cast<size_t>(pP)][f.neighbor] = idx;
                dp.subdomains[static_cast<size_t>(pP)].halo_global_cells.push_back(f.neighbor);
                dp.subdomains[static_cast<size_t>(pP)].halo_owner_part.push_back(pN);
                dp.subdomains[static_cast<size_t>(pP)].halo_owner_local.push_back(
                    dp.cell_to_local[static_cast<size_t>(f.neighbor)]);
            }
            if (halo_maps[static_cast<size_t>(pN)].find(f.owner) ==
                halo_maps[static_cast<size_t>(pN)].end()) {
                int idx = static_cast<int>(
                    dp.subdomains[static_cast<size_t>(pN)].halo_global_cells.size());
                halo_maps[static_cast<size_t>(pN)][f.owner] = idx;
                dp.subdomains[static_cast<size_t>(pN)].halo_global_cells.push_back(f.owner);
                dp.subdomains[static_cast<size_t>(pN)].halo_owner_part.push_back(pP);
                dp.subdomains[static_cast<size_t>(pN)].halo_owner_local.push_back(
                    dp.cell_to_local[static_cast<size_t>(f.owner)]);
            }
        }
    }
    return dp;
}

std::vector<std::vector<double>> DomainPartition::extract_local_with_halos(
    const std::vector<double>& global_field) const {
    std::vector<std::vector<double>> bufs(static_cast<size_t>(num_parts));
    for (int p = 0; p < num_parts; ++p) {
        const auto& sd = subdomains[static_cast<size_t>(p)];
        bufs[static_cast<size_t>(p)].assign(sd.owned_cells.size() + sd.halo_global_cells.size(),
                                            0.0);
        for (size_t i = 0; i < sd.owned_cells.size(); ++i) {
            bufs[static_cast<size_t>(p)][i] =
                global_field[static_cast<size_t>(sd.owned_cells[i])];
        }
    }
    return bufs;
}

void DomainPartition::exchange_halos(std::vector<std::vector<double>>& local_buffers) const {
    for (int p = 0; p < num_parts; ++p) {
        const auto& sd = subdomains[static_cast<size_t>(p)];
        const size_t n_owned = sd.owned_cells.size();
        for (size_t h = 0; h < sd.halo_global_cells.size(); ++h) {
            int owner_p = sd.halo_owner_part[h];
            int owner_loc = sd.halo_owner_local[h];
            local_buffers[static_cast<size_t>(p)][n_owned + h] =
                local_buffers[static_cast<size_t>(owner_p)][static_cast<size_t>(owner_loc)];
        }
    }
}

}  // namespace anupravaha
