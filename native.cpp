// Python research adapter to the same C++ Sketch store as the CLI.
#include "sketch_store.h"
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

namespace py = pybind11;

class Store : public rabbit_tree::SketchStore {
public:
    using SketchStore::SketchStore;
    std::vector<uint32_t> farthest_first(uint32_t budget, const std::vector<uint32_t>& priority,
                                         py::array_t<double, py::array::c_style> cache, int threads) {
        // cache[selection_step, original_sample] retains every selected-to-all
        // distance. Previous selected pairs are copied symmetrically, never
        // recomputed. The caller may supply a writable, file-backed memmap.
        check(priority);
        const size_t n = names.size();
        if (threads <= 0 || budget < 4 || budget > n || priority.size() != n ||
            !cache.writeable() || cache.ndim() != 2 || cache.shape(0) != budget ||
            cache.shape(1) != py::ssize_t(n)) throw std::invalid_argument("invalid farthest-first input");
        std::vector<uint32_t> rank(n, UINT32_MAX), selected_rank(n, UINT32_MAX), order(budget);
        for (uint32_t i = 0; i < priority.size(); ++i) {
            if (rank[priority[i]] != UINT32_MAX) throw std::invalid_argument("priority must be a permutation");
            rank[priority[i]] = i;
        }
        std::vector<double> nearest(n, std::numeric_limits<double>::infinity()), best_value(threads);
        std::vector<uint32_t> best_id(threads, UINT32_MAX);
        double* values = cache.mutable_data();
        uint32_t chosen = priority.front(), center = chosen;
        py::gil_scoped_release release;
        // One persistent team avoids creating a parallel region at each of B steps.
        #pragma omp parallel num_threads(threads)
        {
            const int tid = omp_get_thread_num();
            for (uint32_t step = 0; step < budget; ++step) {
                #pragma omp single
                { center = chosen; order[step] = center; selected_rank[center] = step; }
                double local_best = -1;
                uint32_t local_id = UINT32_MAX;
                #pragma omp for schedule(static) nowait
                for (size_t i = 0; i < n; ++i) {
                    double d;
                    if (selected_rank[i] < step) d = values[size_t(selected_rank[i]) * n + center];
                    else if (i == center) d = 0;
                    else {
                        d = distance(center, uint32_t(i));
                        nearest[i] = std::min(nearest[i], d);
                        if (nearest[i] > local_best || (nearest[i] == local_best &&
                            (local_id == UINT32_MAX || rank[i] < rank[local_id]))) {
                            local_best = nearest[i]; local_id = uint32_t(i);
                        }
                    }
                    values[size_t(step) * n + i] = d;
                }
                best_value[tid] = local_best; best_id[tid] = local_id;
                #pragma omp barrier
                #pragma omp single
                {
                    double best = -1; chosen = UINT32_MAX;
                    for (int t = 0; t < omp_get_num_threads(); ++t) {
                        const auto id = best_id[t];
                        if (id != UINT32_MAX && (best_value[t] > best || (best_value[t] == best &&
                            (chosen == UINT32_MAX || rank[id] < rank[chosen])))) {
                            best = best_value[t]; chosen = id;
                        }
                    }
                }
            }
        }
        pair_evaluations_ += uint64_t(budget) * n - uint64_t(budget) * (budget + 1) / 2;
        return order;
    }
    void cached_matrix(const std::string& path, const std::vector<uint32_t>& ids,
                       const std::vector<uint32_t>& order,
                       py::array_t<double, py::array::c_style> cache) const {
        check(ids); check(order);
        const size_t n = names.size();
        if (cache.ndim() != 2 || cache.shape(0) != py::ssize_t(order.size()) ||
            cache.shape(1) != py::ssize_t(n)) throw std::invalid_argument("invalid cached distance shape");
        std::vector<uint32_t> rank(n, UINT32_MAX);
        for (uint32_t i = 0; i < order.size(); ++i) {
            if (rank[order[i]] != UINT32_MAX) throw std::invalid_argument("duplicate cached center");
            rank[order[i]] = i;
        }
        for (auto id : ids) if (rank[id] == UINT32_MAX) throw std::invalid_argument("missing cached center");
        const double* values = cache.data();
        py::gil_scoped_release release;
        std::ofstream output(path);
        if (!output) throw std::runtime_error("cannot create cached PHYLIP matrix");
        output << ids.size() << '\n' << std::setprecision(17);
        for (size_t i = 0; i < ids.size(); ++i) {
            output << names[ids[i]];
            for (size_t j = 0; j < i; ++j) output << '\t' << values[size_t(rank[ids[i]]) * n + ids[j]];
            output << '\n';
        }
        if (!output) throw std::runtime_error("cached PHYLIP matrix write failed");
    }
    py::array_t<double> rectangle(const std::vector<uint32_t>& queries,
                                   const std::vector<uint32_t>& targets, int threads) {
        if (threads <= 0) throw std::invalid_argument("invalid thread count");
        check(queries); check(targets);
        py::array_t<double> out({py::ssize_t(queries.size()), py::ssize_t(targets.size())});
        auto* data = out.mutable_data();
        {
            py::gil_scoped_release release;
            #pragma omp parallel for num_threads(threads) schedule(static)
            for (size_t i = 0; i < queries.size(); ++i)
                for (size_t j = 0; j < targets.size(); ++j)
                    data[i * targets.size() + j] = distance(queries[i], targets[j]);
        }
        pair_evaluations_ += uint64_t(queries.size()) * targets.size();
        return out;
    }
};

PYBIND11_MODULE(_native, module) {
    py::class_<Store>(module, "Store")
        .def(py::init<uint32_t, int, uint64_t>())
        .def("set_distance_lookup", &Store::set_distance_lookup)
        .def("build", &Store::build, py::call_guard<py::gil_scoped_release>())
        .def("build_flanks", &Store::build_flanks, py::arg("components"), py::arg("threshold"),
             py::arg("threads"), py::arg("shared_core") = false, py::call_guard<py::gil_scoped_release>())
        .def("flank_stats", &Store::flank_stats)
        .def("components", &Store::components, py::arg("threshold"), py::arg("threads"),
             py::arg("method") = "components", py::arg("profile") = false, py::call_guard<py::gil_scoped_release>())
        .def("release_index", &Store::release_index, py::call_guard<py::gil_scoped_release>()).def("rectangle", &Store::rectangle)
        .def("farthest_first", &Store::farthest_first, py::arg("budget"), py::arg("priority"),
             py::arg("cache").noconvert(), py::arg("threads"))
        .def("cached_matrix", &Store::cached_matrix, py::arg("path"), py::arg("ids"),
             py::arg("order"), py::arg("cache").noconvert())
        .def("matrix", &Store::matrix, py::call_guard<py::gil_scoped_release>()).def("save_packed", &Store::save_packed, py::call_guard<py::gil_scoped_release>())
        .def_readonly("names", &Store::names).def_readonly("sketch_seconds", &Store::sketch_seconds)
        .def_readonly("index_seconds", &Store::index_seconds).def_readonly("grouping_seconds", &Store::grouping_seconds)
        .def_readonly("grouping_log", &Store::grouping_log).def_property_readonly("pair_evaluations", &Store::pair_evaluations);
}
