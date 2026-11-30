/*
 * Copyright (c) 2011-2015:  G-CSC, Goethe University Frankfurt
 * Author: Ingo Heppner, based on code of the sample plugin by Sebastian Reiter
 * 
 * This file is part of UG4.
 * 
 * UG4 is free software: you can redistribute it and/or modify it under the
 * terms of the GNU Lesser General Public License version 3 (as published by the
 * Free Software Foundation) with the following additional attribution
 * requirements (according to LGPL/GPL v3 §7):
 * 
 * (1) The following notice must be displayed in the Appropriate Legal Notices
 * of covered and combined works: "Based on UG4 (www.ug4.org/license)".
 * 
 * (2) The following notice must be displayed at a prominent place in the
 * terminal output of covered works: "Based on UG4 (www.ug4.org/license)".
 * 
 * (3) The following bibliography is recommended for citation and must be
 * preserved in all covered files:
 * "Reiter, S., Vogel, A., Heppner, I., Rupp, M., and Wittum, G. A massively
 *   parallel geometric multigrid solver on hierarchically distributed grids.
 *   Computing and visualization in science 16, 4 (2013), 151-164"
 * "Vogel, A., Reiter, S., Rupp, M., Nägel, A., and Wittum, G. UG4 -- a novel
 *   flexible software system for simulating pde based models on high performance
 *   computers. Computing and visualization in science 16, 4 (2013), 165-179"
 * 
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU Lesser General Public License for more details.
 */

// include bridge
#include "bridge/bridge.h" // seems to be not always necessary!?
#include "bridge/util.h"
#include "bridge/util_domain_algebra_dependent.h"

// lib_disc includes
#include "lib_disc/function_spaces/grid_function.h"
#include "lib_disc/function_spaces/interpolate.h"
#include "lib_disc/function_spaces/interpolate_inner.h"


#include "common/ug_config.h"
#include "common/error.h"
#include <string>

#include "s1t_phreeqc.h"
#include "ug4_phreeqc.h"

using namespace std;
using namespace ug::bridge;

#ifdef UG_PARALLEL
#include "pcl/pcl_util.h"
#endif

namespace ug{
namespace PhreeqC{

/** 
 *  \defgroup phreeqc_plugin PhreeqC
 *  \ingroup plugins_experimental
 *  This plugin provides an interface to PhreeqC, a C/C++ program for geochemical
 *  calculations (cf. http://wwwbrr.cr.usgs.gov/projects/GWC_coupled/phreeqc/)
 *  \{
 */

int PhreeqCPluginPhreeqCExample(const char* databasefile)
{
	IPhreeqc iphreeqc;
  
	if (iphreeqc.LoadDatabase(databasefile) != 0) {
		std::cout << iphreeqc.GetErrorString() << std::endl;
		return EXIT_FAILURE;
	}
  
	iphreeqc.AccumulateLine("TITLE Example 2.--Temperature dependence of solubility");
	iphreeqc.AccumulateLine("                  of gypsum and anhydrite             ");
	// Test: Führt Ein Typo wie "SOLTION" statt "SOLUTION" zu einem Fehler? Antwort: Nein
	if (iphreeqc.AccumulateLine("SOLUTION 1 Pure water                                 ") != 0) std::cout << "Fehler in phreeqc_example: " << iphreeqc.GetErrorString() << std::endl;;
	iphreeqc.AccumulateLine("        pH      7.0                                   ");
	iphreeqc.AccumulateLine("        temp    25.0                                  ");
	iphreeqc.AccumulateLine("EQUILIBRIUM_PHASES 1                                  ");
	iphreeqc.AccumulateLine("        Gypsum          0.0     1.0                   ");
	iphreeqc.AccumulateLine("        Anhydrite       0.0     1.0                   ");
	iphreeqc.AccumulateLine("REACTION_TEMPERATURE 1                                ");
	iphreeqc.AccumulateLine("        25.0 75.0 in 51 steps                         ");
	iphreeqc.AccumulateLine("SELECTED_OUTPUT                                       ");
	iphreeqc.AccumulateLine("        -file   ex2.sel                               ");
	iphreeqc.AccumulateLine("        -temperature                                  ");
	iphreeqc.AccumulateLine("        -si     anhydrite  gypsum                     ");
	iphreeqc.AccumulateLine("END                                                   ");
  
	if (iphreeqc.RunAccumulated() != 0) {
		std::cout << iphreeqc.GetErrorString() << std::endl;
		return EXIT_FAILURE;
	}
  
	VAR v;
	::VarInit(&v);
  
	std::cout << "selected-output:" << std::endl;
	for (int i = 0; i < iphreeqc.GetSelectedOutputRowCount(); ++i) {
		for (int j = 0; j < iphreeqc.GetSelectedOutputColumnCount(); ++j) {
			if (iphreeqc.GetSelectedOutputValue(i, j, &v) == VR_OK) {
				switch (v.type) {
				case TT_LONG:
					std::cout << v.lVal << " ";
					break;
				case TT_DOUBLE:
					std::cout << v.dVal << " ";
					break;
				case TT_STRING:
					std::cout << v.sVal << " ";
					break;
				case TT_EMPTY:
					std::cout << "<empty> ";
					break;
				case TT_ERROR:
					std::cout << "<error> ";
					break;
				}
			}
			::VarClear(&v);
		}
		std::cout << std::endl;
	}
	return EXIT_SUCCESS;
}
	
void PhreeqCPluginSaysHello()
{
#ifdef UG_PARALLEL
	pcl::SynchronizeProcesses();
	cout << "Hello, I'm your plugin on proc " <<
				pcl::ProcRank() << "." << endl;
	pcl::SynchronizeProcesses();
#else
	UG_LOG("Hello, I'm your personal plugin in serial environment!\n");
#endif
}

void CrashFct(const string& reason)
{
	UG_THROW("I Crash because: "<< reason);
}

void CrashFctFatal(const string& reason)
{
	UG_THROW("I Crash fatal because: "<< reason);
}

void PhreeqCPluginCrashes()
{
	try{
		CrashFct("Some funny reason");
	}
	catch(bad_alloc& err)
	{
		UG_LOG("Bad Alloc");
	}
	UG_CATCH_THROW("Something wrong in PhreeqCPluginCrashes");
}

void PhreeqCPluginCrashesFatal()
{
	try{
		CrashFctFatal("Some fatal reason");
	}
	catch(bad_alloc& err)
	{
		UG_LOG("Bad Alloc");
	}
	UG_CATCH_THROW("Something wrong in PhreeqCPluginCrashesFatal");
}

/**
 * Class exporting the functionality of the plugin. All functionality that is to
 * be used in scripts or visualization must be registered here.
 */
struct Functionality
{

/**
 * Function called for the registration of Domain and Algebra dependent parts
 * of the plugin. All Functions and Classes depending on both Domain and Algebra
 * are to be placed here when registering. The method is called for all
 * available Domain and Algebra types, based on the current build options.
 *
 * @param reg				registry
 * @param parentGroup		group for sorting of functionality
 */
template <typename TDomain, typename TAlgebra>
static void DomainAlgebra(Registry& reg, string grp)
{
//	useful defines
	string domAlgSuffix = GetDomainAlgebraSuffix<TDomain,TAlgebra>();
	string tag = GetDomainAlgebraTag<TDomain,TAlgebra>();
	//static const int dim = TDomain::dim;
	string dimSuffix = GetDimensionSuffix<TDomain::dim>();

//	typedefs
	typedef ug::GridFunction<TDomain, TAlgebra> TFct;
	//typedef typename TAlgebra::vector_type vector_type;

// 	S1TPhreeqC
	{
		typedef S1TPhreeqC<TAlgebra> T;
		string name = string("S1TPhreeqC").append(dimSuffix).append(domAlgSuffix);
		reg.add_class_<T>(name, grp, "S1TPhreeqC")
			.add_constructor()
			.add_method("set_phreeqc_database",  &T::set_phreeqc_database)
			.add_method("set_phreeqc_inputfile", &T::set_phreeqc_inputfile)
			.add_method("set_phreeqc_outputfile",&T::set_phreeqc_outputfile)
			.add_method("set_phreeqc_outputfile_on",&T::set_phreeqc_outputfile_on)
			.add_method("solve_example",         &T::solve_example)
			.add_method("run_phreeqc_standalone",&T::run_phreeqc_standalone)
			.add_method("set_verbosity",         &T::set_verbosity)
			.add_method("set_evalpoint",         &T::set_evalpoint)
			.add_method("phreeqc_problem_setup", &T::phreeqc_problem_setup)
			.add_method("init_phreeqc",          &T::init_phreeqc)
			.add_method("s1t_advection_step",    &T::s1t_advection_step)
			.add_method("print_outflow",         &T::print_outflow)
			.set_construct_as_smart_pointer(true);
		reg.add_class_to_group(name, "S1TPhreeqC", tag);
	}

// 	UG4PhreeqC
	{
		typedef UG4PhreeqC<TAlgebra, TFct> T;
		string name2 = string("UG4PhreeqC").append(dimSuffix).append(domAlgSuffix);
		reg.add_class_<T>(name2, grp, "UG4PhreeqC")
			.add_constructor()
			.add_method("set_phreeqc_database",  &T::set_phreeqc_database)
			.add_method("set_phreeqc_inputfile", &T::set_phreeqc_inputfile)
			.add_method("set_phreeqc_outputfile",&T::set_phreeqc_outputfile)
			.add_method("set_phreeqc_outputfile_on",&T::set_phreeqc_outputfile_on)
			.add_method("run_phreeqcrm_standalone",&T::run_phreeqcrm_standalone)
			.add_method("set_verbosity",         &T::set_verbosity)
			.add_method("set_evalpoint",         &T::set_evalpoint)
			.add_method("phreeqc_problem_setup", &T::phreeqc_problem_setup)
			.add_method("init_phreeqc",          &T::init_phreeqc)
			.add_method("call_phreeqc",          &T::call_phreeqc)
			.add_method("call_print",            &T::call_print)
			//.add_method("ug4_advection_step",    &T::ug4_advection_step)
			.add_method("print_outflow",         &T::print_outflow)
			.set_construct_as_smart_pointer(true);
		reg.add_class_to_group(name2, "UG4PhreeqC", tag);
	}

}

/**
 * Function called for the registration of Domain dependent parts
 * of the plugin. All Functions and Classes depending on the Domain
 * are to be placed here when registering. The method is called for all
 * available Domain types, based on the current build options.
 *
 * @param reg				registry
 * @param parentGroup		group for sorting of functionality
 */
template <typename TDomain>
static void Domain(Registry& reg, string grp)
{
//	useful defines
	string suffix = GetDomainSuffix<TDomain>();
	string tag = GetDomainTag<TDomain>();

}

/**
 * Function called for the registration of Dimension dependent parts
 * of the plugin. All Functions and Classes depending on the Dimension
 * are to be placed here when registering. The method is called for all
 * available Dimension types, based on the current build options.
 *
 * @param reg				registry
 * @param parentGroup		group for sorting of functionality
 */
template <int dim>
static void Dimension(Registry& reg, string grp)
{
//	useful defines
	string suffix = GetDimensionSuffix<dim>();
	string tag = GetDimensionTag<dim>();

}

/**
 * Function called for the registration of Algebra dependent parts
 * of the plugin. All Functions and Classes depending on Algebra
 * are to be placed here when registering. The method is called for all
 * available Algebra types, based on the current build options.
 *
 * @param reg				registry
 * @param parentGroup		group for sorting of functionality
 */
template <typename TAlgebra>
static void Algebra(Registry& reg, string grp)
{
//	useful defines
	string suffix = GetAlgebraSuffix<TAlgebra>();
	string tag = GetAlgebraTag<TAlgebra>();

}

/**
 * Function called for the registration of Domain and Algebra independent parts
 * of the plugin. All Functions and Classes not depending on Domain and Algebra
 * are to be placed here when registering.
 *
 * @param reg				registry
 * @param parentGroup		group for sorting of functionality
 */
static void Common(Registry& reg, string grp)
{
	reg.add_function("PhreeqCPluginSaysHello",       &PhreeqCPluginSaysHello, grp)
		.add_function("PhreeqCPluginCrashes",        &PhreeqCPluginCrashes, grp)
		.add_function("PhreeqCPluginCrashesFatal",   &PhreeqCPluginCrashesFatal, grp)
		.add_function("PhreeqCPluginPhreeqCExample", &PhreeqCPluginPhreeqCExample, grp);
;
}

}; // end Functionality

// end group sample_plugin
/// \}

}// end of namespace PhreeqC


/**
 * This function is called when the plugin is loaded.
 */
extern "C" void
InitUGPlugin_PhreeqC(Registry* reg, string grp)
{
	grp.append("/PhreeqC");
	typedef PhreeqC::Functionality Functionality;

	try{
		RegisterCommon<Functionality>(*reg,grp);
		RegisterDimensionDependent<Functionality>(*reg,grp);
		RegisterDomainDependent<Functionality>(*reg,grp);
		RegisterAlgebraDependent<Functionality>(*reg,grp);
		RegisterDomainAlgebraDependent<Functionality>(*reg,grp);
	}
	UG_REGISTRY_CATCH_THROW(grp);
}

extern "C" UG_API void
FinalizeUGPlugin_PhreeqC()
{
}

}//	end of namespace ug
