/*!
 *
﻿ * Copyright (C) 2015 Technical University of Liberec.  All rights reserved.
 * 
 * This program is free software; you can redistribute it and/or modify it under
 * the terms of the GNU General Public License version 3 as published by the
 * Free Software Foundation. (http://www.gnu.org/licenses/gpl-3.0.en.html)
 * 
 * This program is distributed in the hope that it will be useful, but WITHOUT
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
 *
 * 
 * @file    application_base.hh
 * @brief   
 */

#ifndef APPLICATION_BASE_HH_
#define APPLICATION_BASE_HH_

#include "system/python_loader.hh"
#include "coupling/hc_explicit_sequential.hh"
#include "coupling/balance.hh"
#include "system/armadillo_tools.hh"
//
#include <iostream>
#include <fstream>
#include <regex>
#include <boost/program_options/parsers.hpp>
#include <boost/program_options/variables_map.hpp>
#include <boost/program_options/options_description.hpp>


#include <string>
#include <mpi.h>
#include <stdarg.h>                  // for va_list
#include <stdio.h>                   // for FILE

#include "config.h"                  // for FLOW123D_HAVE_PETSC
#include "petscsys.h"                // for PetscErrorCode
#include "system/exceptions.hh"      // for ExcStream, operator<<, EI, TYPED...

#include "input/type_output.hh"
#include "input/accessors.hh"
#include "input/reader_to_storage.hh"
#include "input/reader_internal_base.hh"


#pragma once
#define FLOW123D_EXPORT __attribute__((visibility("default")))

//#ifdef FLOW123D_HAVE_PETSC
//#include "petsc.h"
//#endif

using namespace std;

// Exception that prints the signal number and name.
TYPEDEF_ERR_INFO( EI_Signal, int);
TYPEDEF_ERR_INFO( EI_SignalName, string);
TYPEDEF_ERR_INFO( EI_EnvArg, string);
DECLARE_EXCEPTION( ExcSignal, << "[ Signal " << EI_Signal::val << " (" << EI_SignalName::val << ") received! ]" );
DECLARE_EXCEPTION( ExcInvalidEnvArgType, << "Invalid type of environment argument " << EI_EnvArg::qval << "! ]" );


/// Dispatch equivalent types between C++ and pybind11
template <typename T>
struct PythonType;

template <>
struct PythonType<bool> {
    using type = pybind11::bool_;
};

template <>
struct PythonType<int> {
    using type = pybind11::int_;
};

template <>
struct PythonType<double> {
    using type = pybind11::float_;
};

template <>
struct PythonType<std::string> {
    using type = pybind11::str;
};


/**
 * Data class.
 *
 * Holds data processed from command-line arguments.
 */
class RunEnv {
private:
	/// Parse and check correct type of dict[key] value
	template <typename T>
	T parse_dict_value(const pybind11::dict &dict, const std::string &key, const T &default_value)
	{
	    if (!dict.contains(key)) {
	        return default_value;
	    }

	    pybind11::handle value = dict[key.c_str()];

	    if (!pybind11::isinstance<typename PythonType<T>::type>(value)) {
	        THROW( ExcInvalidEnvArgType() << EI_EnvArg(key) );
	    }

	    return pybind11::cast<T>(value);
	}

public:
    DECLARE_INPUT_EXCEPTION( ExcNoRunOption, << "No run option should be catched. Seeng this message is an error.\n" );

    /// Constructor
    RunEnv();

    /// Constructor, initialize data
    FLOW123D_EXPORT RunEnv(int argc, char ** argv);

    /// Set data from pybind11 dictionary
    FLOW123D_EXPORT void set_from_python(const py::dict &env_args);

    /**
     * Displays program version and build info.
     * Pass version information to Profiler.
     *
     * TODO: Split these two functionalities.
     */
    void display_version();


    /**
     * Log file name argument - passed to system_init; "" means default, "\n" means no logging
     * TODO: move whole system_init into Application, use singleton for some runtime global options
     * for the Flow123d library.
     */
    string log_filename_;

    ///  Optional file name for output of PETSc parameters.
    ///  Has to be set in @p parse_cmd_line()
    string petsc_redirect_file_;

    /// Turn off signal handling useful to debug with valgrind.
    bool signal_handler_off_; // to RunEnv

    /// If true, we do output of profiling information.
    bool use_profiler_;

    /// If true, memory monitoring is switched on
    bool memory_monitoring_;

    /// Description of possible command line arguments.
    string program_arguments_desc_;

    /// location of the profiler report file
    string profiler_path_; // to RunEnv

    /// Input (working) directory
    string input_dir_;

    /// Output directory
    string output_dir_;

    // if there is "solve" option
    string input_filename_;
};



/**
 * Base virtual class of Flow123D application.
 *
 * Contains base methods of application for initialization, run and finalization which is used in derived class.
 *
 * Usage:
 @code
 class Application : public ApplicationBase {
 public:
   Application(int argc, char ** argv); // constructor
 protected:
   virtual void run(); // implementation of pure virtual method
   virtual void after_run(); // overriding of parent method
 }
 @endcode
 *
 */
class Application {
public:
    TYPEDEF_ERR_INFO( EI_InputVersionStr, string);
    DECLARE_EXCEPTION( ExcVersionFormat,
            << "Wrong format of the version specification: "
            << EI_InputVersionStr::qval);
    DECLARE_INPUT_EXCEPTION( ExcUnknownProblem, << "Problem type not implemented.\n" );

    /// Return codes of application
	static const int exit_success = 0;
    static const int exit_failure = 1;
    static const int exit_output = 0;	//return code if printout (text, JSON or LaTeX) is run

    static bool petsc_initialized;
    static bool permon_initialized;



    /// Root of the Input::Type tree. Description of whole input structure.
    static Input::Type::Record & get_input_type();


    /**
	 * Constructor
	 *
	 * Construction is done in init method. We need to call virtual methods during construction.
	 */
	Application(RunEnv run_env);


    /**
     * Read main input file
     *
     * Returns accessor to the root Record.
     */
    Input::Record read_input();

    /**
     * Read input from Python dictionary.
     *
     * Returns accessor to the root Record.
     */
    FLOW123D_EXPORT Input::Record read_input(const py::dict &input);

    FLOW123D_EXPORT void init_python(const py::dict &env_args);

    /**
     * Run application.
     *
     * Read input and call overloaded run(Input::Record)
     */
    void create_problem(int argc, char ** argv);

    /// Solve problem.
    void create_problem(Input::Record i_rec);


    /**
     * Check pause_after_run flag defined in input file.
     */
    void run_problem();



//    /**
//     * Parse command line parameters.
//     * @param[in] argc       command line argument count
//     * @param[in] argv       command line arguments
//     */
//     void parse_cmd_line(const int argc, char ** argv);



    /// Destructor
    ~Application();

protected:
    /// Common part of C++ a nd Python module initialization
    void init_modules(int argc, char ** argv);




	/**
	 * Read system parameters, open log.
	 */
	void system_init( MPI_Comm comm, const string &log_filename);


	/**
	 * Implement printf function for PETSc with support for redirecting.
	 */
#ifdef FLOW123D_HAVE_PETSC
	static PetscErrorCode petscvfprintf(FILE *fd, const char format[], va_list Argp);
#endif

	/**
	 * Initialize PETSC.
	 */
	void petsc_initialize(int argc, char ** argv);

	/**
	 * Finalize PETSC. If finalization failed return nonzero value.
	 */
	int petcs_finalize();

	/**
	 * Initialize PERMON.
	 */
	void permon_initialize(int argc, char ** argv);

	/**
	 * Finalize PERMON. If finalization failed return nonzero value.
	 */
	int permon_finalize();

    /// Data given by parsing of command line arguments.
    RunEnv run_environment_;

    /// File handler for redirecting PETSc output
    static FILE *petsc_output_;


    /// Get version of program and other base data from rev_num.h and store them to map
    //Input::Type::RevNumData get_rev_num_data();

    /// Main Flow123d problem
    HC_ExplicitSequential *problem_;

    //int passed_argc_;
    //char ** passed_argv_;

    /// If true, preserves output of balance in YAML format. Not used now.
    //bool yaml_balance_output_;

    /// root input record
    Input::Record root_record;

};





#endif /* APPLICATION_BASE_HH_ */
