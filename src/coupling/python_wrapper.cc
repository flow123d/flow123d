/**
 * @file python_wrapper.cc
 * @brief Python entry point for running Flow123d.
 */

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <string>
#include <vector>

#include "coupling/application.hh"


RunEnv create_run_env(const pybind11::dict &env_args)
{
    RunEnv env;
    env.set_from_python(env_args);
    return env;
}

PYBIND11_MODULE(flow123d_python_api, m) {
    m.doc() = "Python interface to Flow123d";

    pybind11::class_<RunEnv>(m, "RunEnv")
        .def(pybind11::init([](const pybind11::dict &env_args) {
            return create_run_env(env_args);
        }), pybind11::arg("env_args"))
        .def(pybind11::init([](const std::vector<std::string> &args) {
            std::vector<std::vector<char>> storage;
            storage.reserve(args.size());
            for (const auto &arg : args) {
                storage.emplace_back(arg.begin(), arg.end());
                storage.back().push_back('\0');
            }
            std::vector<char *> argv;
            argv.reserve(storage.size() + 1);
            for (auto &arg : storage) argv.push_back(arg.data());
            argv.push_back(nullptr);
            return RunEnv(static_cast<int>(args.size()), argv.data());
        }), pybind11::arg("argv"))
        .def_readwrite("log_filename", &RunEnv::log_filename_)
        .def_readwrite("petsc_redirect_file", &RunEnv::petsc_redirect_file_)
        .def_readwrite("signal_handler_off", &RunEnv::signal_handler_off_)
        .def_readwrite("use_profiler", &RunEnv::use_profiler_)
        .def_readwrite("memory_monitoring", &RunEnv::memory_monitoring_)
        .def_readwrite("program_arguments_desc", &RunEnv::program_arguments_desc_)
        .def_readwrite("profiler_path", &RunEnv::profiler_path_)
        .def_readwrite("input_dir", &RunEnv::input_dir_)
        .def_readwrite("output_dir", &RunEnv::output_dir_)
        .def_readwrite("input_filename", &RunEnv::input_filename_);

    m.def(
        "run",
        [](const pybind11::dict &input, const pybind11::dict &env_args) {
            Application app( create_run_env(env_args) );
            app.init_python(env_args);

            Input::Record record = app.read_input(input);
            app.create_problem(record);
            app.run_problem();
        },
        pybind11::arg("input"),
		pybind11::arg("env_args") = pybind11::dict()
    );
}
