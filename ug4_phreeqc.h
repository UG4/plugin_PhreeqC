/*
 * Copyright (c) 2011-2015:  G-CSC, Goethe University Frankfurt
 * Author: Ingo Heppner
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

/**
 * ug4_phreeqc.h
 *
 *  Created on: 25.01.2016
 *      Author: Ingo Heppner
 *      Purpose: Realize the "ug4-phreeqc" coupling
 *               Derived from s1t_phreeqc.h. It resembles the way PhreeqC was coupled to r3t:
 *                  1. The PhreeqC module consists of only one cell; that
 *                  2. is processed in s1t_advection_step over and over again
 *               ==> only one SOLUTION_MODIFY block for the current cell is
 *               prepared and executed; all other PhreeqC reactants that are not
 *               transported (EXCHANGE etc.) are handled via a DUMP string per cell
 *               (see details below).


Goal for the final coupling of PhreeqC to ug4: We have two Main methods:
init_phreeqc - called before time loop starts (ug3: phreeqc_main() (defined in RNT/rnt/pclib/phreeqc_main.c),  called by TSFV_PreProcess() (defined in RNT/rnt/pclib/rsysfv.c)
               this "coupling method" has to call especially the "open database" methode from the IPhreeqC lib.
call_phreeqc - called after every time step   (ug3: call_phreeqc() (defined in RNT/rnt/phreeqc/r3t_phreeqc.c), called by TSFV_PostProcess() (defined in RNT/rnt/pclib/rsysfv.c)
               this "coupling method" has to call particularily the proper "solve/run" method of the IPhreeqC lib.

********************
First step:
********************
Realize a kind of "ug4-s1t-phreeqc" (s1t: simple 1-D transport) within ug4 - DONE!

Improvements: Is it really necessary to execute block SELECTED_OUTPUT twice?
And, similar, is it nec. to repeat the execution of the content of the input file
(added in front of the COPY blocks)?
==> Answer to both questions (tested first by modifying the 'task_str' string in advect_mod.py): NO!
==> Corresponding blocks not included - DONE!

In detail:
1. Commenting out 'task_str += selected_output' at the end ==> completely identical results!
2. Commenting out also 'task_str = initial_conditions + "\n"' at the beginning ==> Some lines of the results differ only slightly in the 17th decimal place!
==> It is obviously not necessary to add these two blocks here and execute them again (at least for this problem).
And: Now the number of lines corresponds with the number of cells! I.e. for a column with e.g. 40 cells there are now only 41 rows in the selected output (given by phreeqc.row_count)!
One more since there is that additional SOLUTION 0!

Second test with ug4 (this file): Both blocks commented out ==> identical results w.r.t. to transported components.
Only the - very small - values for charge balance (cb) differ slightly (compare test_phreeqc_plugin_example11_nCells40_10.log with test_phreeqc_plugin_example11_nCells40_11.log).

********************
Second step:
********************
Resemble the way PhreeqC was coupled to r3t:
1. The PhreeqC module consists of only one cell; that
2. is processed in s1t_advection_step over and over again.
==> We need s1t data structures for storing solution quantities that are more appropriate to ug4's data structures:
A Vector of maps per cell, that stores all component concentrations per cell - DONE!

The map for the specified (range of) cell(s) is filled by copy_selected_output_to_ug4s1t() (from values of the corresponding selected output row).
The length of that vector is determined by PhreeqC (from its selected output).
Same is valid for the component names - but these names are compared with those defined in the LUA script defining the simulation to check if definition for ug4 and PhreeqC matches.

This works in principle but resulting graph differs from reference result, probably since exchange quantities etc. are not modified

==> Since its not yet clear (needs further investigations) how these quantities can be saved from time step to time step via the "selected output" mechanism used for transported quantities
if only one PhreeqC cell a "DUMP string" per cell was introduced which might be a performance bottle neck.
If this is figured out an improvement would be to store also exchange quantities as (node) values in ug4-s1t, and to prepare and execute also EXCHANGE_MODIFY blocks etc.

Outline of this coupling:
1. PhreeqC is initialized by executing its input file; a DUMP string is created and stored for every cell/node of the problem (e.g. the cells of a column in a 1D model)
2. PhreeqC's "SELECTED_OUTPUT" block is constructed using the names of the components ("pollutants") transported by ug4, as defined in the LUA script.
3. Before each call of PhreeqC's "RUN_CELLS ..." string
3.1 first a cell specific DUMP string is executed to restore the "content" of the corresponding cell, and
3.2 second a block "SOLUTION_MODIFY" is constructed using the (new) ug4-s1t solution values, with which the PhreeqC cell is updated.
4. After each call of PhreeqC's "RUN_CELLS ..." string the PhreeqC result is copied back to ug4,
and finally the DUMP string of the cell is updated.

********************
Final step:
********************
Coupling with ug4 data structures:

(A) In init_phreeqc_phrq() (numbering of items has gaps due to simplifications of the first solution):
1. Run PhreeqC for the first time to process its input file
2. Define block 'SELECTED_OUTPUT' and run that string
3. Create initial RUN_CELLS string and run it - for cell 0 and 1: 'RUN_CELLS; -cells 0-1'

Extract component names, as defined by SELECTED_OUTPUT

4. Extract concentrations by calling copy_selected_output_to_ug4s1t(0, 1); (the first time)

[
Not necessary here:
5. Extract inflow and initial values and
8. Copy initial values to all other cells
]
9. Create DUMP string and execute it, store DUMP string for each cell in the column


(B) In call_phreeqc():
1.  Transfer solution data ug4 ==> PhreeqC:
1.1 run string DUMP_STRING (stored as attachment) to get cell content from previous time step
1.2 create SOLUTION_MODIFY, create run string

2.  execute SOLUTION_MODIFY and run string (run SOLUTION_MODIFY is strictly spoken part of the transfer ug4 ==> PhreeqC)

3.  Transfer solution data PhreeqC ==> ug4:
3.1 Execute copy_selected_output_to_ug4()
3.2 Extract values from PhreeqC's selected output
3.3 Update dump string (store in attachment)

********************
Unclear:
********************
* Is it necessary to convert transported reactants w.r.t to its units appropriately
  (molalities (PhreeqC) <--> concentrations (ug4-s1t)) when transferred between PhreeqC and ug4?
  Since ug4-s1t uses the same units as PhreeqC for these quantities this is not necessary here.
  If yes: In ug4 the proper place would be a method like s1t_advection_step().
* Technical things: Access to map values via keys:
  Is it sufficient to do this via operator [] (e.g. m_mUG4ComponentValues[<key>]),
  assuming that there is an element with key <key> in the map (since otherwise
  such an element is automatically inserted).
  Or should one always use via find(<key>) (that returns an iterator to the element
  with key <key> if found)? Including error handling?
  ==> Currently find(<key>) is used only in a check method that can be called in the beginning!
*/

#ifndef __UG4_PHREEQC_H__
#define __UG4_PHREEQC_H__

#define _USE_PHREEQCRM_NO
#define _WRITE_GNUPLOT_FILE_PER_TIMESTEP_NO


// Include IPhreeqC header
#include  "IPhreeqc.hpp"

// Include PhreeqcRM header
#ifdef _USE_PHREEQCRM_
#include "PhreeqcRM.h"
#endif

#ifdef UG_PARALLEL
#include "lib_algebra/parallelization/parallelization_util.h"
#endif

// includes as in interpolate.h - maybe not everything is necessary
#include "lib_grid/tools/subset_group.h"

#include "lib_disc/domain_util.h"
#include "lib_disc/common/groups_util.h"
#include "lib_disc/local_finite_element/local_finite_element_provider.h"
#include "lib_disc/spatial_disc/user_data/const_user_data.h"
#include "lib_disc/reference_element/reference_mapping.h"

#include "common/math/math_vector_matrix/math_vector_functions.h"

namespace ug{


template <typename TAlgebra, typename TGridFunction>
class UG4PhreeqC  //: public IReaction???<TAlgebra>
{

public:
	//	Algebra type
	typedef TAlgebra algebra_type;

	//	Vector type
	typedef typename TAlgebra::vector_type vector_type;

	// Dictionaries etc. for storing ug4-s1t values
	typedef std::vector<std::string>                      KeyVector;
	typedef std::map< std::string, std::vector<number> >  MapOfVectorOfNumbers;
	typedef std::map< std::string, number>                MapOfNumber;
	typedef std::vector< MapOfNumber >                    VecOfMaps;
	typedef std::vector<std::string>                      VecOfStrings;
	
private:

	// An instance of class IPhreeqc
	IPhreeqc m_IPHreeqc;

	SubsetGroup m_ssGrp; ///< the subset group (if subsets specified)

	// files and names
	const char* m_PhreeqCDatabase;
	const char* m_PhreeqCInputfile;
	const char* m_PhreeqCOutputfile;
	const char* m_GnuplotFileBasename;

	bool m_printToPhreeqCOutputfile;
	//bool m_printToPhreeqCSelectedOutputfile;

	std::string m_CompUnit;

	KeyVector m_vPhreeqCKeywords;
	bool m_UsePhreeqCKeyword_SOLUTION; // is probably always contained in PhreeqC input but keyword can apparently be omitted in DUMP string 
	bool m_UsePhreeqCKeyword_EXCHANGE;
	bool m_UsePhreeqCKeyword_EQUILIBRIUM_PHASES;
	bool m_UsePhreeqCKeyword_SURFACE;
	bool m_UsePhreeqCKeyword_GAS_PHASE;
	bool m_UsePhreeqCKeyword_SOLID_SOLUTION;
	
	// Members for an implementation of "ug4-s1t-phreeqc" - a "simple 1-D transport" (s1t)
	// coupled with PhreeQc, based on ug4 - but not using its dof's, as a proof of concept:
	// Containers holding names and values of components
	KeyVector            m_vUG4TransportedCompNames; // Defined by LUA script that defines the whole simulation
	KeyVector            m_vAllCompNames;   // Names of transported components plus additional PhreeqC comps ("cb", "H", "O", added by PhreeqC (at least for example 11))
	const KeyVector*     m_vUG4OutflowCompNames;   // Names of components whose values should be extracted as outflow

	VecOfMaps            m_vMapOfAllCompValues; // main data structures of ug4-s1t,
	                                            // holding component values (unknowns)
	                                            // per cell as a map, stored in a
	                                            // vector for all cells

	MapOfNumber          m_mUG4InflowValues;
	MapOfNumber          m_mUG4InitialValues;
	MapOfVectorOfNumbers m_mUG4OutflowValuesOverShifts;

	// a vector storing EXCHANGE (and may be further PhreeqC reactants) in raw
	// format for each UG4 cell
	VecOfStrings         m_vUG4CellsDumpString;

	// For the final coupling: Declare attachments per vertex holding DUMP strings
///	domain type
	typedef typename TGridFunction::domain_type domain_type;

///	grid type
	typedef typename domain_type::grid_type grid_type;
	grid_type m_grid;
	
	// global dimension
	int m_dim;
	
/// Declare the attachment-type
	typedef Attachment<std::string> AString;

/// Create a unique id for your attachment
	AString m_aDumpStr;
	Grid::VertexAttachmentAccessor<AString> m_aaDumpStr;

	// Some strings that are executed via IPhreeqC's 'RunString()' method (they
	// are currently created and cleared immediately after usage - need not
	// necessarily be members)
	std::string m_SelectedOutputString;
	std::string m_RunCellsString;
	std::string m_DumpString; // a single dump string used for constructing DUMP
	                          // strings (that are  later stored per cell in
	                          // m_vUG4CellsDumpString)
	
	// Some numbers
	int m_verbosity;
	size_t m_numCells;
	size_t m_numTransportedComps;
	MathVector<2> m_evalpoint;      // point for which "breakthrough curve" is determined (normally last cell, at outflow boundary)

public:

	UG4PhreeqC() :
		m_PhreeqCDatabase(NULL),
		m_PhreeqCInputfile(NULL),
		m_PhreeqCOutputfile(NULL),
		m_GnuplotFileBasename(NULL),
		m_printToPhreeqCOutputfile(false),
		m_UsePhreeqCKeyword_SOLUTION(false),
		m_UsePhreeqCKeyword_EXCHANGE(false),
		m_UsePhreeqCKeyword_EQUILIBRIUM_PHASES(false),
		m_UsePhreeqCKeyword_SURFACE(false),
		m_UsePhreeqCKeyword_GAS_PHASE(false),
		m_UsePhreeqCKeyword_SOLID_SOLUTION(false),
		m_verbosity(0)
	{

	};

	virtual ~UG4PhreeqC() {
	};

	//	Name of this class
	virtual const char* name() const {return "UG4PhreeqC";}

	// Some methods for a "basic problem init":
	//	Set PhreeqC database
	void set_phreeqc_database(const char* file) {
		UG_LOG("UG4PhreeqC::set_phreeqc_database:    Database    '" << file << "' chosen!\n");
		m_PhreeqCDatabase = file;
	}

	//	Set PhreeqC input file
	void set_phreeqc_inputfile(const char* file) {
		UG_LOG("UG4PhreeqC::set_phreeqc_inputfile:   Input file  '" << file << "' chosen!\n");
		m_PhreeqCInputfile = file;
	}
	
	//	Set PhreeqC output file
	void set_phreeqc_outputfile(const char* file) {
		UG_LOG("UG4PhreeqC::set_phreeqc_outputfile:  Output file '" << file << "' chosen!\n");
		m_PhreeqCOutputfile = file;
	}

	//	Enable/disable writing to PhreeqCs output file
	void set_phreeqc_outputfile_on(bool print2outputfile) {
		UG_LOG("UG4PhreeqC::set_phreeqc_outputfile_on: Printing to PhreeqC output file " << (print2outputfile ? "enabled (slowdowns to be expected)" : "disabled") << "!\n");
		m_printToPhreeqCOutputfile = print2outputfile;
	}
	
	//	Setup PhreeqC problem
	void phreeqc_problem_setup(const char* fname,
							   const char* keywords,
							   const char* cmpnames, const char* cmpunit)
	{
		
		// 1. Base name of Gnuplot file / DUMP file
		UG_LOG("UG4PhreeqC::phreeqc_problem_setup: Base name of Gnuplot file: '" << fname << "'.\n");
		m_GnuplotFileBasename = fname;
		
		// 2. PhreeqC keywords that should be used for construction of DUMP strings
		UG_LOG("UG4PhreeqC::phreeqc_problem_setup: Construct dump strings containing the following keywords:\n");
		std::string keywordsString(keywords);
		TokenizeString(keywordsString, m_vPhreeqCKeywords, ',');
		for (size_t i = 0; i < m_vPhreeqCKeywords.size(); i++)
		{
			if (m_vPhreeqCKeywords[i].compare("solution") == 0) {
				UG_LOG("\t -solution\n");
				m_UsePhreeqCKeyword_SOLUTION = true;
			} else
			if (m_vPhreeqCKeywords[i].compare("exchange") == 0) {
				UG_LOG("\t -exchange\n");
				m_UsePhreeqCKeyword_EXCHANGE = true;
			} else
			if (m_vPhreeqCKeywords[i].compare("equilibrium_phases") == 0) {
				UG_LOG("\t -equilibrium_phases\n");
				m_UsePhreeqCKeyword_EQUILIBRIUM_PHASES = true;
			} else
			if (m_vPhreeqCKeywords[i].compare("surface") == 0) {
				UG_LOG("\t -surface\n");
				m_UsePhreeqCKeyword_SURFACE = true;
			} else
			if (m_vPhreeqCKeywords[i].compare("gas_phase") == 0) {
				UG_LOG("\t -gas_phase\n");
				m_UsePhreeqCKeyword_GAS_PHASE = true;
			} else
			if (m_vPhreeqCKeywords[i].compare("solid_solution") == 0) {
				UG_LOG("\t -solid_solution\n");
				m_UsePhreeqCKeyword_SOLID_SOLUTION = true;
			}
		}
		UG_LOG("\n");
		
		// 3. Set names of PhreeqC's reactants that are transported by ug4 ("pollutants"
		// in reminiscence to the corresponding config file of good ol' RNT). These
		// names must match the names defined in the SOLUTION blocks of PhreeqC's
		// input file (this is checked in init_phreeqc()).
		std::string compsString(cmpnames);
		TokenizeString(compsString, m_vUG4TransportedCompNames, ',');
		if (m_vUG4TransportedCompNames.empty())
		{
			UG_THROW("UG4PhreeqC::phreeqc_problem_setup: Huh - no transported components as reactants for PhreeqC defined???");
		} else {
			UG_LOG("UG4PhreeqC::phreeqc_problem_setup: Transported components as defined in LUA script:");
			for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++)
			{
				UG_LOG("\t'" << m_vUG4TransportedCompNames[cc].c_str() << "'");
			}
			UG_LOG("\n");
		}
		m_numTransportedComps = m_vUG4TransportedCompNames.size();

		// 4. Set unit (as found in PhreeqC input file and specified in LUA script)
		UG_LOG("UG4PhreeqC::phreeqc_problem_setup: Unit of transported components: " << cmpunit << "\n");
		m_CompUnit = cmpunit;

		// 5. Set number of cells in column
		m_numCells = 1; // Only one PhreeqC cell used: cell 1, plus one additional cell 0,
		                // used by PhreeqC for realizing inflow conditions; vector of maps
		                // m_vMapOfAllCompValues still used for resizing that vector here
		UG_LOG("UG4PhreeqC::phreeqc_problem_setup: Construct a column of '" << m_numCells << "' cells" <<
			   " - TODO: Get rid of this variable (still used in file naming and sizing of maps)!\n");

	}

	//	Set verbosity level
	void set_verbosity(int verblevel) {
		UG_LOG("UG4PhreeqC::set_verbosity: Set verbosity level to '" << verblevel << "'!\n");
		m_verbosity = verblevel;
	}


	//	Set evaluation point
	void set_evalpoint(number x, number y) {
		UG_LOG("UG4PhreeqC::set_evalpoint: Set evaluation point to [" << x << ", " << y << "]!\n");
		m_evalpoint[0] = x;
		m_evalpoint[1] = y;
	}

	// Call PhreeqcRM (PhreeqcRM -- A reaction module for transport simulators 
	// based on the geochemical model PHREEQC.
	// See http://wwwbrr.cr.usgs.gov/projects/GWC_coupled/phreeqc/index.html
	// for the sources etc.
	// Cf. https://github.com/simulkade/chalkgeochem/ for the statements below.
	int run_phreeqcrm_standalone(void)
	{
#ifdef _USE_PHREEQCRM_
		int nxyz = 1;
		int nthreads = 1;
		int status;
		std::string filePrefix("surf_cmplx");
		
		UG_LOG("UG4PhreeqC::run_phreeqc_standalone: Create an instance of 'PhreeqcRM'!\n");
		PhreeqcRM  phreeqc_rm(nxyz, nthreads);

		status = phreeqc_rm.SetComponentH2O(false); // SetComponentH2O(false) is what we observe with IPhreeqC
		status = phreeqc_rm.SetFilePrefix(filePrefix);
		
		if ((status = phreeqc_rm.OpenFiles()) != 0) { // opens log file and output file in $UG4_ROOT/bin/
			UG_LOG("run_phreeqcrm_standalone: PhreeqcRM error status '" << status << "' - ");
			phreeqc_rm.DecodeError(status);
			UG_THROW("Unable to open files with (hard coded) prefix '" << filePrefix << "'!\n");
		}

		// Set concentration units
		UG_LOG("1. Settings:\n");
		UG_LOG("1.1 Set concentration units:\n");
		status = phreeqc_rm.SetUnitsSolution(2);      // 1, mg/L; 2, mol/L; 3, kg/kgs
		status = phreeqc_rm.SetUnitsPPassemblage(1);  // 0, mol/L cell; 1, mol/L water; 2 mol/kg rock
		status = phreeqc_rm.SetUnitsExchange(1);      // 0, mol/L cell; 1, mol/L water; 2 mol/kg rock
		status = phreeqc_rm.SetUnitsSurface(2);       // 0, mol/L cell; 1, mol/L water; 2 mol/kg rock
		status = phreeqc_rm.SetUnitsGasPhase(1);      // 0, mol/L cell; 1, mol/L water; 2 mol/kg rock
		status = phreeqc_rm.SetUnitsSSassemblage(1);  // 0, mol/L cell; 1, mol/L water; 2 mol/kg rock
		status = phreeqc_rm.SetUnitsKinetics(1);      // 0, mol/L cell; 1, mol/L water; 2 mol/kg rock

		UG_LOG("1.2 Set time conversion, representative volumen, porosity, saturation:\n");
		// Set conversion from seconds to user units (days)
		double time_conversion = 1.0 / 86400;
		status = phreeqc_rm.SetTimeConversion(time_conversion);
		// Set representative volume
		std::vector<double> rv;
		rv.resize(nxyz, 1.0);
		status = phreeqc_rm.SetRepresentativeVolume(rv);
		// Set initial porosity
		std::vector<double> por;
		por.resize(nxyz, 0.2);
		status = phreeqc_rm.SetPorosity(por);
		// Set initial saturation
		std::vector<double> sat;
		sat.resize(nxyz, 1.0);
		status = phreeqc_rm.SetSaturation(sat);

//here we map the transport grids to the chemistry solver
//in this case, I'm solving chemistry in all the grids.
//however, we can have fewer chemistry cells to save calculation time
		UG_LOG("2. Map transport grid to the chemistry solver\n");
		std::vector<int> grid2chem;
		grid2chem.resize(nxyz, -1);
		for (int i=0; i<nxyz; i++)
		{
			grid2chem[i]=i;
		}
		if ((status= phreeqc_rm.CreateMapping(grid2chem)) != 0) {
			UG_LOG("run_phreeqcrm_standalone: PhreeqcRM error status '" << status << "' - ");
			phreeqc_rm.DecodeError(status);
			UG_THROW("Error executing phreeqc_rm.CreateMapping(grid2chem)\n");
		}
		if ((status = phreeqc_rm.LoadDatabase(m_PhreeqCDatabase)) != 0) {
			UG_LOG("run_phreeqcrm_standalone: PhreeqcRM error status '" << status << "' - ");
			phreeqc_rm.DecodeError(status);
			UG_THROW("Unable to load database '" << m_PhreeqCDatabase << "'!\n");
		}
		UG_LOG("3. Run input file '" << m_PhreeqCInputfile << "' (for workers, initial phreeqc instance, and utility instance)'!\n");
		// 'true' for workers, 'true' for initial phreeqc, 'true' for utility
		if ((status = phreeqc_rm.RunFile(true, true, true, m_PhreeqCInputfile)) != 0) {
			UG_LOG("run_phreeqcrm_standalone: PhreeqcRM error status '" << status << "' - ");
			phreeqc_rm.DecodeError(status);
			UG_THROW("Error executing 'RunFile(" << m_PhreeqCInputfile << ")'!\n");
		}

		UG_LOG("4. Transfer solutions and reactants from the InitialPhreeqc instance to the reaction-module workers by runnning phreeqc_rm.InitialPhreeqc2Module(Initial_conditions1)\n");
		std::vector<int> ic1;
		ic1.resize(nxyz*7, -1);
		// Note: The following settings are processed by InitialPhreeqc2Module() (and subsequently called functions/methods)
		// and must fit the definitions in the PhreeqC input file. E.g. the line 'ic1[3*nxyz + i] =  1;' means that the
		// PhreeqC input fil must contain a block SURFACE
		for (int i = 0; i < nxyz; i++)
		{
			ic1[         i] =  1;    // Solution 1
			ic1[  nxyz + i] = -1;    // Equilibrium phases none
			ic1[2*nxyz + i] = -1;    // Exchange none
			ic1[3*nxyz + i] =  1;    // Surface 1
			ic1[4*nxyz + i] = -1;    // Gas phase none
			ic1[5*nxyz + i] = -1;    // Solid solutions none
			ic1[6*nxyz + i] = -1;    // Kinetics none
		}
		if ((status = phreeqc_rm.InitialPhreeqc2Module(ic1)) != 0) {
			UG_LOG("run_phreeqcrm_standalone: PhreeqcRM error status '" << status << "' - ");
			phreeqc_rm.DecodeError(status);
			UG_THROW("Error executing 'InitialPhreeqc2Module(ic1)!\n");
		}

		UG_LOG("5. Run phreeqc_rm.FindComponents()\n");
		int ncomps = phreeqc_rm.FindComponents(); // accumulates a list of elements
		UG_LOG("FindComponents() returned ncomps = '"<< ncomps << "'\n");

// This is not necessary; just to show that the molar weight can be shown for elements
// GetComponents return the elements that are listed by the FindComponents call
		const std::vector<std::string> &components = phreeqc_rm.GetComponents();
		const std::vector<double> & gfw = phreeqc_rm.GetGfw();
		for (int i = 0; i < ncomps; i++)
		{
			std::ostringstream strm;
			strm.width(10);
			strm << components[i] << "    " << gfw[i] << "\n";
			phreeqc_rm.OutputMessage(strm.str());
			phreeqc_rm.ScreenMessage(strm.str()); // prints the message on the screen
		}
// prints a list of elements with their molecular weight

		UG_LOG("number of components: '"<< components.size() << "'\n");
		// *** NOW THE IMPORTANT PART ***
		// working with concentrations
		UG_LOG("I.  working with concentrations\n");
		// we run the model once to equilibrate the system at time zero
		UG_LOG("1. Run the model once to equilibrate the system at time zero\n");
		std::vector<double> c;
		phreeqc_rm.SetTime(0.0);
		phreeqc_rm.SetTimeStep(0.0);
		UG_LOG("1.1 Run phreeqc_rm.RunCells():\n");
		phreeqc_rm.RunCells();
		UG_LOG("1.2 Run phreeqc_rm.GetConcentrations():\n");
		phreeqc_rm.GetConcentrations(c);

		UG_LOG("\nnumber of components: '"<< components.size() << "'\n");

		for (int i = 0; i < ncomps; i++)
		{
			std::ostringstream strm;
			strm.width(10);
			strm << components[i] << "    " << c[i] << "\n";
			//phreeqc_rm.OutputMessage(strm.str());
			phreeqc_rm.ScreenMessage(strm.str()); // prints the message on the screen
		}

// working with species
		UG_LOG("II. working with species\n");
		//UG_LOG("1. Run phreeqc_rm.InitialPhreeqc2Module()\n");
		//status = phreeqc_rm.InitialPhreeqc2Module(ic1);
		UG_LOG("1. Run phreeqc_rm.SetSelectedOutputOn(true), phreeqc_rm.SetSpeciesSaveOn(true)\n");
		status = phreeqc_rm.SetSelectedOutputOn(true);
		status = phreeqc_rm.SetSpeciesSaveOn(true);
		UG_LOG("2. Run phreeqc_rm.FindComponents()\n");
		ncomps = phreeqc_rm.FindComponents();
		int nspecies = phreeqc_rm.GetSpeciesCount();
		const std::vector<std::string> &species = phreeqc_rm.GetSpeciesNames();
		std::vector<double> cs;
		phreeqc_rm.RunCells();
		phreeqc_rm.GetSpeciesConcentrations(cs);
		UG_LOG("\nnumber of aqueous species: "<< nspecies << "\n");
		for (int i = 0; i < nspecies; i++)
		{
			std::ostringstream strm;
			strm.width(10);
			strm << species[i] << "    " << cs[i] << "\n";
			//phreeqc_rm.OutputMessage(strm.str());
			phreeqc_rm.ScreenMessage(strm.str()); // prints the message on the screen
		}

		/*
// one issue is that the surface species are not among the species. we have to obtain
//their values with getselectedoutput function. This is the way it works.
		status = phreeqc_rm.SetCurrentSelectedOutputUserNumber(1); //SELECTED_OUTPUT user number
		std::vector<double> so;
		int col = phreeqc_rm.GetSelectedOutputColumnCount();
		status = phreeqc_rm.GetSelectedOutput(so);
		std::vector<std::string> headings;
		headings.resize(col);
		std::cerr << "     Selected output: " << "\n";
		for (int j = 0; j < col; j++)
		{
			status = phreeqc_rm.GetSelectedOutputHeading(j, headings[j]);
			std::cerr << "          " << j << " " << headings[j] << ": " << so[j] << "\n";
		}

// Now I'm going to plot the surface charge changes versus sulfate concentration
		status = phreeqc_rm.SetSpeciesSaveOn(false);
		double t=0;
		int n_point=10;
		std::vector<double> s_charge;
		s_charge.resize(n_point, -1);
		for (int i=0; i<n_point; i++)
		{
			t+=0.1;
			phreeqc_rm.SetTime(t);
			phreeqc_rm.SetTimeStep(0.0);
			c[9]+=0.000005; // sulfur concentration
			phreeqc_rm.SetConcentrations(c);
			phreeqc_rm.RunCells();
			status = phreeqc_rm.GetSelectedOutput(so);
			s_charge[i]=so[0]/(so[0]+so[1]+so[2]); //sum of surface charge
			UG_LOG(s_charge[i] << "\n");
//        for (int j = 0; j < col; j++)
//        {
//          status = phreeqc_rm.GetSelectedOutputHeading(j, headings[j]);
//          std::cerr << "          " << j << " " << headings[j] << ": " << so[j] << "\n";
//        }

		}

		for (int i = 0; i < ncomps; i++)
		{
			std::ostringstream strm;
			strm.width(10);
			strm << components[i] << "    " << c[i] << "\n";
			//phreeqc_rm.OutputMessage(strm.str());
			phreeqc_rm.ScreenMessage(strm.str()); // prints the message on the screen
		}
		 */
#else
		UG_LOG("********************************************************************************\n");
		UG_LOG("*** NOTE: Method UG4PhreeqC:run_phreeqcrm_standalone() currently does        ***\n");
		UG_LOG("*** nothing. You have to download and install PhreeqcRM in order to use it.  ***\n");
		UG_LOG("*** Also one has to define the macro _USE_PHREEQCRM_ (top of this file) to   ***\n");
		UG_LOG("*** activate this method.                                                    ***\n");
		UG_LOG("********************************************************************************\n");
#endif
		
		return 0;
	}

// Some helper methods	
	void gnuplot_outfilename(std::string& nameOut, std::string nameIn, number si, int step)
	{
		//	copy name
		nameOut = nameIn;

		// 	add step
		//	create stringstream
		std::stringstream ss;

		//	print stringstream
		ss << "_ss" << std::setfill('0') << std::setw(2) << si << "_st" << std::setfill('0') << std::setw(4) << step;

		//	append to string
		nameOut.append(ss.str());

		// 	add file extension
		nameOut.append(".out");
	}
	

	/*********************************************************************************
	   Methods for an implementation of a "ug4-s1t-phreeqc" (s1t: simple 1-D transport)
	   for testing / proof of concept of the ug4-PhreeqC coupling (in the LUA script
	   they must be used together with the above methods for defining a PhreeqC database
	   and PhreeqC input file; see d3f_app/artificial/test_phreeqc_plugin.lua). 
	**********************************************************************************/
	////////////////////////////////////////////////////////////////////////////
	// Some helper methods
	////////////////////////////////////////////////////////////////////////////

	// Build RUN_CELLS string - for only one cell
	void make_run_string(std::string& stringOut, size_t cell)
	{
		stringOut.clear();
		
		std::stringstream ss;
		ss << "RUN_CELLS; -cells " << cell << "\n"; //; END

		//	append to string
		stringOut.append(ss.str());
	}

	// Build RUN_CELLS string - for a range of cells
	void make_run_string(std::string& stringOut, size_t cell0, size_t cell1)
	{
		stringOut.clear();

		std::stringstream ss;
		ss << "RUN_CELLS; -cells " << cell0 << "-" << cell1 << "\n"; //; END

		//	append to string
		stringOut.append(ss.str());
	}

	// Build SELECTED_OUTPUT data block
	void make_selected_output_string_test(std::string& stringOut)
	{
		stringOut.clear();

		std::stringstream ss;
		ss << "SELECTED_OUTPUT\n";
		ss << "    -reset false\n"; 
		ss << "    -charge_balance\n";
		ss << "    -totals    ";
		for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++) {
			ss << m_vUG4TransportedCompNames[cc] << "\t";
		}
		ss << "H\tO";
		ss << "\n";
		//ss << "END\n";
		
		//	append to string
		stringOut.append(ss.str());
	}

	void make_selected_output_string(std::string& stringOut)
	{
		stringOut.clear();

		std::stringstream ss;
		ss << "SELECTED_OUTPUT\n";
		ss << "    -reset false\n"; 
		ss << "USER_PUNCH\n";
		ss << "    -headings    ";
		//ss << "cb\tH\tO\t";
		for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++) {
			ss << m_vUG4TransportedCompNames[cc] << "\t";
		}
		ss << "cb\tH\tO";
		ss << "\n";
		
		// charge balance, H, and O - 'TOT()', 'TOTMOL()' etc. are specific
		// functions defined for a BASIC interpreter built into PhreeqC, see
		// http://wwwbrr.cr.usgs.gov/projects/GWC_coupled/phreeqc/phreeqc3-html/phreeqc3-54.htm,
		// table 8. 'TOT()' returns moles per kilogram water (mol/kgw, i.e. molality),
		// whereas 'TOTMOLE()' returns moles.
		std::string phreeqc_basic_func("TOT"); // TODO: Generalize unit handling!
		//if ( (m_CompUnit.compare("mol/l") == 0) || (m_CompUnit.compare("mmol/l") == 0)) {
			phreeqc_basic_func.append("MOLE");
		//}
		
		// 11032016: reversed order here (first pollutants, then additional PhreeqC components)
		int lineno = 10;
		ss << lineno << "   w = " << "TOT" << "(\"water\")\n";
		lineno += 10;
		//ss << lineno << "   PUNCH CHARGE_BALANCE, TOTMOLE(\"H\"), TOTMOLE(\"O\")\n";
		//lineno += 10;
		
		// All other elements
		for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++) {
			ss << lineno << "   PUNCH " << /*"w*" << */ phreeqc_basic_func << "(\"" << m_vUG4TransportedCompNames[cc] << "\")\n";
			lineno += 10;
		}
		ss << lineno << "   PUNCH CHARGE_BALANCE, TOTMOLE(\"H\"), TOTMOLE(\"O\")\n";

		//	append to string
		stringOut.append(ss.str());
	}

	// Build DUMP data block for output (dumping) of PhreeqC results for any
	// reactant in the RAW format, so that the PreeqC state regarding these
	// quantities can be transferred between PhreeqC and ug4.
	//
	// REMARK: Adding "-solution" to the DUMP string is apparently not necessary
	// (but does also not harm) - maybe because the solution state is transferred
	// via the "selected output" mechanism!
	void make_dump_string(std::string& stringOut, size_t cell, size_t step, bool toFile)
	{
		std::string filename;

		if (toFile == true) {
			std::string tmp_str;
			tmp_str = m_GnuplotFileBasename;
			
			// Create dump file name
			gnuplot_outfilename(filename, tmp_str.append("_dump"), cell, step);
		}
		
		stringOut.clear();

		std::stringstream ss;
		ss << "DUMP\n";
		if (toFile == true) {
			ss << "-file " << filename << "\n";
			ss << "-append false\n";
		}
		if (m_UsePhreeqCKeyword_SOLUTION)           ss << "-solution "             << cell << "\n"; // omitting dumping "SOLUTION" produces nearly identical results for example 11
		                                                                                            // (diffs max. in 9th decimal place)!
		if (m_UsePhreeqCKeyword_EXCHANGE)           ss << "-exchange "             << cell << "\n";
		
		// Dump also other PhreeqC reactants (EQUILIBRIUM_PHASES, SURFACE etc.), dependent of what is found in PhreeqC's input file:
		if (m_UsePhreeqCKeyword_EQUILIBRIUM_PHASES) ss << "-equilibrium_phases "   << cell << "\n"; // not yet tested
		if (m_UsePhreeqCKeyword_SURFACE)            ss << "-surface "              << cell << "\n"; // not yet tested
		if (m_UsePhreeqCKeyword_GAS_PHASE)          ss << "-gas_phase "            << cell << "\n"; // not yet tested
		if (m_UsePhreeqCKeyword_SOLID_SOLUTION)     ss << "-solid_solution "       << cell << "\n"; // not yet tested
		ss << "END\n";

		//	append to string
		stringOut.append(ss.str());
	}

	// Build COPY blocks - deprecated (method was used for the very first realization of s1t-PhreeqC coupling,
	// where each physical cell in the column was resembled by one PhreeqC cell)
	void make_copy_string(std::string& stringOut, size_t cell0, size_t cell1)
	{
		stringOut.clear();

		std::stringstream ss;
		if (m_UsePhreeqCKeyword_SOLUTION)           ss << "COPY solution           1 " << cell0 << "-" << cell1 << "\n";
		if (m_UsePhreeqCKeyword_EXCHANGE)           ss << "COPY exchange           1 " << cell0 << "-" << cell1 << "\n";
		if (m_UsePhreeqCKeyword_EQUILIBRIUM_PHASES) ss << "COPY equilibrium_phases 1 " << cell0 << "-" << cell1 << "\n";
		if (m_UsePhreeqCKeyword_SURFACE)            ss << "COPY surface            1 " << cell0 << "-" << cell1 << "\n";
		if (m_UsePhreeqCKeyword_GAS_PHASE)          ss << "COPY gas_phase          1 " << cell0 << "-" << cell1 << "\n";
		if (m_UsePhreeqCKeyword_SOLID_SOLUTION)     ss << "COPY solid_solution     1 " << cell0 << "-" << cell1 << "\n";
		ss << "END\n";

		//	append to string
		stringOut.append(ss.str());
	}

	// SOLUTION_MODIFY blocks contains all components, plus charge balance (cb), H and O
	void make_solution_modify_string(std::string& stringOut, size_t phrqc_cell, size_t ug4_cell)
	{
		stringOut.clear();

		MapOfNumber *conc_for_cell_map = &m_vMapOfAllCompValues[ug4_cell];

		// Define new solution composition for cell 'ug4_cell' from ug4-s1t conc values
		number val_cb = (*conc_for_cell_map)["cb"];
		number val_H  = (*conc_for_cell_map)["H"];
		number val_O  = (*conc_for_cell_map)["O"];

		std::stringstream ss;
		
		// Increase precision to match precision of SOLUTION_RAW blocks written by IPhreeqC:
		//int old_precision = std::cout.precision();
		int new_precision = std::numeric_limits<double>::digits10-1; // should be something like 15-1 (i.e. DBL_DIG-1; cf. precision set in IPhreeqC's Solution.cxx)
		ss.precision(new_precision);

		ss << "SOLUTION_MODIFY " << phrqc_cell   << "\n";
		ss << "   -cb      "     << val_cb       << "\n"; 
		ss << "   -total_h "     << val_H        << "\n"; 
		ss << "   -total_o "     << val_O        << "\n"; 
		ss << "   -totals  "     << "\n"; 

		// Totals are only transported components:
		for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++) {
			number val = (*conc_for_cell_map)[m_vUG4TransportedCompNames[cc]];
			ss << "            " << m_vUG4TransportedCompNames[cc] << "\t" << val << "\n";
		}

		//	append to string
		stringOut.append(ss.str());

	}

	// methods for printing component values
	void print_ug4s1t_map_of_numbers(const MapOfNumber &conc_map)
	{
		for (MapOfNumber::const_iterator it = conc_map.begin(); it != conc_map.end(); ++it)
			UG_LOG("\t" << it->first << " :\t" << std::scientific << it->second << " (via map iterator)\n");
	}
	
	void print_ug4s1t_components_for_cell(size_t ug4_cell)
	{
		UG_LOG("Selected output values as stored in ug4-s1t (map) for cell " << ug4_cell);
		UG_LOG(" (" << m_vMapOfAllCompValues.size() << " cells in total (including cell 0)):\n");

		print_ug4s1t_map_of_numbers(m_vMapOfAllCompValues[ug4_cell]);
		
		// a second time, by iterating over component names
		MapOfNumber *conc_for_cell_map = &(m_vMapOfAllCompValues[ug4_cell]);
		for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++) {
			number val = (*conc_for_cell_map)[m_vAllCompNames[cc]];
			UG_LOG("\t" << m_vAllCompNames[cc] << " :\t" << std::scientific << val << " (via iterating over cmp names)\n");
		}
	}

	void print_ug4s1t_transported_components_for_cell(size_t ug4_cell)
	{
		UG_LOG("Selected output values as stored in ug4-s1t (map) for cell " << ug4_cell << " - access via m_vUG4TransportedCompNames as keys (i.e. only transported components):\n");

		MapOfNumber *conc_for_cell_map = &m_vMapOfAllCompValues[ug4_cell];
		for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++) {
			number val = (*conc_for_cell_map)[m_vUG4TransportedCompNames[cc]];
			UG_LOG("\t" << m_vUG4TransportedCompNames[cc] << " :\t" << std::scientific << val << " (via iterating over cmp names)\n");
		}
	}

	// a generic print method - intended to replace all those other 'print_ug4...' methods
	void print_ug4_components_in_map_for_keys(MapOfNumber &conc_map, const KeyVector* keys) //_and_cell(..., size_t ug4_cell)
	{
		
		std::string key;
		for (size_t cc = 0; cc < keys->size(); cc++) {

			key = (*keys)[cc];
			
			number val = conc_map[key];
			UG_LOG("\t" << std::setw(6) << key << " :\t" << std::setw(13) << std::scientific << val << "\n"); //(" (via iterating over cmp names)\n");

		}
	}

	// A method for extracting the values for a given cell, typically the last
	// cell in the column, as outflow values.
	void extract_outflow_values_of_cell(MapOfNumber &conc_map, const KeyVector* keys, size_t step)
	{
		
		std::string key;
		for (size_t cc = 0; cc < keys->size(); cc++) {

			key = (*keys)[cc];
			
			number val = conc_map[key];
			m_mUG4OutflowValuesOverShifts[key].push_back(val);
		}
		m_mUG4OutflowValuesOverShifts["step"].push_back(step);
	}

	// The following two methods are central in transferring result data between
	// PhreeqC and ug4-s1t. We do this in two steps, using the following two
	// methods that read PhreeqC's "selected output" that contains the relevant
	// results of a PhreeqC computation:
	// The first method, extract_comp_names_from_selected_output(), extracts only
	// the names of the components once. These names are in the following used as
	// keys to access map elements.
	// The second, copy_selected_output_to_ug4s1t(), extracts and transfers the
	// result values (currently molalities) into ug4-s1t's data structures
	void extract_comp_names_from_selected_output(void)
	{
		VAR v;
		::VarInit(&v);

		// First row of PhreeqC's selected output should always contain the
		// component names - which are used as keys.
		// ASSUMPTION (affirmed so far): Extraction of keys can be done only once
		// (by calling this method in init_phreeqc(). In addition the order of
		// reactants w.r.t. output columns does apparently not change.

		size_t nCols = m_IPHreeqc.GetSelectedOutputColumnCount();
		for (size_t cj = 0; cj < nCols; ++cj) {
			if (m_IPHreeqc.GetSelectedOutputValue(0, cj, &v) == VR_OK) {
				//if (v.type == TT_STRING) // appears to be not necessary - values in the very first row should always be strings!
					m_vAllCompNames.push_back(v.sVal);
			}
			::VarClear(&v);
		} // end extracting keys
	}

	// This method transfers result data from PhreeqC to ug4-s1t:
	// It extracts PhreeqC SOLUTION data from PhreeqC's "selected output"
	// and transfers it into ug4-s1t's m_vMapOfAllCompValues maps:
	// For each cell in the specified range of cells construct a dictionary
	// where component names are keys, and values are molality values.
	//
	// The first row of PhreeqC's "selected output" should always contain the
	// component names - which are used as keys. We extract these names in
	// method extract_comp_names_from_selected_output().
	// All other rows should contain molalities for all components (one per
	// column) specified in the previously defined and executed SELECTED_OUTPUT
	// string. So there should be no need to check if there is a column for
	// each component in PhreeqC's selected output!
	//
	// UNCLEAR: Do we need a conversion from molalities to concentrations in
	//          transferring data between PhreeqC and ug4?
	//          For PhreeqC ==> ug4 this can be achieved by modifying the
	//          corresponding definition in make_selected_output_string().
	//          How to do it for ug4 ==> PhreeqC?
	//          Here in ug4-s1t it is not necessary since currently
	//          ug4-s1t uses the same units as PhreeqC for these quantities.

	void copy_selected_output_to_ug4s1t(size_t ug4_cell0, size_t ug4_cell1)
	{
		if (m_verbosity > 6) UG_LOG("copy_selected_output_to_ug4s1t: Range = [" << ug4_cell0 << ", " << ug4_cell1 << "]\n");
		
		VAR v;
		::VarInit(&v);

		size_t nCols = m_IPHreeqc.GetSelectedOutputColumnCount();
		size_t nRows = m_IPHreeqc.GetSelectedOutputRowCount();
		size_t row_start = ug4_cell0 + 1; // since currently ug4_cell0 is always 0, row_start is actually 1
		size_t row_end   = ug4_cell1 + 1; // since currently ug4_cell0 is always 1, row_start is actually 2
		
		if (nCols != m_vAllCompNames.size())
			UG_THROW("copy_selected_output_to_ug4s1t: Number of columns in selected output = '" << nCols << "' does not match number of all components!?\n");
		if (row_start < 1 || row_end >= nRows)
			UG_LOG("copy_selected_output_to_ug4s1t: row_start = " << row_start << " or row_end = " << row_end << " out of range!\n");

		// Rows with ri > 0 contain molalities of all components ==> Store that
		// data in a temporary map.
		MapOfNumber tmp_conc_map;
		
		for (size_t ri = row_start; ri <= row_end; ++ri) {
			if (m_verbosity > 6) UG_LOG("   extract selected output for row " << ri << " (cell " << ri-1 << ") ...");
			for (size_t cj = 0; cj < nCols; ++cj) {
				if (m_verbosity > 6) UG_LOG("Col " << cj << " (" << m_vAllCompNames[cj] << "): \t");
				if (m_IPHreeqc.GetSelectedOutputValue(ri, cj, &v) == VR_OK) {
					//if (v.type == TT_DOUBLE) { // if should be not necessary - values in the next rows should always be doubles
						if (m_verbosity > 8) UG_LOG("" << std::scientific << v.dVal << "\t");
						tmp_conc_map[m_vAllCompNames[cj]] = v.dVal;
					//}
				}
				::VarClear(&v);
			}
			if (m_verbosity > 8) UG_LOG("\n");

			m_vMapOfAllCompValues[ri-1] = tmp_conc_map;

			if (m_verbosity > 6) UG_LOG(" done!\n");
		}

		if (m_verbosity > 6) UG_LOG("copy_selected_output_to_ug4s1t - END!\n");
	} // end of copy_selected_output_to_ug4s1t (for a range of cells)

	void copy_selected_output_to_ug4s1t(size_t ug4_cell)
	{
		if (m_verbosity > 8) UG_LOG("copy_selected_output_to_ug4s1t for cell [" << ug4_cell << "]\n");
		
		VAR v;
		::VarInit(&v);

		size_t nCols = m_IPHreeqc.GetSelectedOutputColumnCount();
		size_t nRows = m_IPHreeqc.GetSelectedOutputRowCount();

		if (nCols != m_vAllCompNames.size())
			UG_THROW("copy_selected_output_to_ug4s1t: Number of columns in selected output = '" << nCols << "' does not match number of all components!?\n");
		if (nRows < 2)
			UG_THROW("copy_selected_output_to_ug4s1t: Number of rows = '" << nRows << "' is too small!?\n");
		
		// Rows with ri > 0 contain molalities of all components ==> Store that
		// data in a temporary map.
		MapOfNumber tmp_conc_map;

		size_t ri = 1; // only one row with data (row index 1) expected in this case!
		if (m_verbosity > 8) UG_LOG("   extract selected output for row " << ri << " (cell " << ri-1 << ") ...");
		for (size_t cj = 0; cj < nCols; ++cj) {
			if (m_verbosity > 8) UG_LOG("Col " << cj << " (" << m_vAllCompNames[cj] << "): \t");
			if (m_IPHreeqc.GetSelectedOutputValue(ri, cj, &v) == VR_OK) {
				//if (v.type == TT_DOUBLE) { // if should be not necessary - values in the next rows should always be doubles
					if (m_verbosity > 9) UG_LOG("" << std::scientific << v.dVal << "\t");
					tmp_conc_map[m_vAllCompNames[cj]] = v.dVal;
				//}
			}
			::VarClear(&v);
		}
		if (m_verbosity > 9) UG_LOG("\n");

		m_vMapOfAllCompValues[ug4_cell] = tmp_conc_map;

		if (m_verbosity > 8) UG_LOG(" done!\n");

		if (m_verbosity > 8) UG_LOG("copy_selected_output_to_ug4s1t - END!\n");
	} // end of copy_selected_output_to_ug4s1t (for one cell)

	void print_outflow(size_t step)
	{
		std::stringstream ss;

		// Create output filename - for output in "Gnuplot" format
		std::string filename;
		std::string tmp_str;
		tmp_str = m_GnuplotFileBasename;
		gnuplot_outfilename(filename, tmp_str.append("_bt"), m_evalpoint[0], step);

		//	open file
		FILE* file;
		file = fopen(filename.c_str(), "w");
		if (file == NULL)
			UG_THROW("# print_outflow: Cannot print to file.");

		UG_LOG("print_outflow: Print outflow values to file '" << filename << "' ...");
		// 	Write to file
		fprintf(file, "# Outflow values printed by 'print_outflow()':\n");
		fprintf(file, "# Content of cell: %4lu, step = %4lu \n", m_numCells, step);

		// Header with format
		fprintf(file, "# Format:\n");
		ss << "#";
		for (MapOfVectorOfNumbers::const_iterator it = m_mUG4OutflowValuesOverShifts.begin(); it != m_mUG4OutflowValuesOverShifts.end(); ++it) {
			ss << "\t" << it->first << "\t";
		}
		ss << "\n";
		fprintf(file, "%s", ss.str().c_str());
		ss.str(""); // clear string stream content
		
		// Values - get vector for one key to determine length of output (number of shifts):
		std::vector<number> *outconc_for_key = &(m_mUG4OutflowValuesOverShifts["step"]);
		size_t nShifts = outconc_for_key->size();
		//UG_LOG("print_outflow: nShifts = " << nShifts << "\n");

		for (size_t cs = 0; cs < nShifts; ++cs) {
			for (MapOfVectorOfNumbers::iterator it = m_mUG4OutflowValuesOverShifts.begin(); it != m_mUG4OutflowValuesOverShifts.end(); ++it) {
				outconc_for_key = &(it->second);
				ss << "" << std::scientific << (*outconc_for_key)[cs] << "\t";
			}
			ss << "\n";
			fprintf(file, "%s", ss.str().c_str());
			ss.str(""); // clear string stream content
		}
		fprintf(file, "# Outflow values - END!\n");
		fclose(file);

		UG_LOG(" done!\n");
		
	} // End of print_outflow()

	
	////////////////////////////////////////////////////////////////////////////
	// init_phreeqc() - initialization 1st of PhreeqC, 2nd of ug4!
	////////////////////////////////////////////////////////////////////////////

/**
 * This method transfers a grid function from ug4 to PhreeqC and vice versa on a vertex loop.
 * Thus, it can only be used if all degrees of freedom are located in the vertices only (e.g. P1
 * finite elements).
 *
 * It is derived from function Interpolate() (dependance on spInterpolFunction removed) and
 * InterpolateOnVertices() (which is called from within Interpolate() if bUseP1Interpolation
 * is false).
 * Furthermore, this method should handle *all* transported components at once instead of
 * just one component, as the above underlying functions do.
 *
 * @param[in] spGridFct					grid function
 * @param[in] subsets					names of subsets where components have to be transferred
 * @param[in] step						step - only for output
 * @param[in] time						time point - only for output
 */
	//template <typename TGridFunction>
	void init_phreeqc(TGridFunction* spGridFct,
					  const char* subsets,
					  size_t step,
					  number time)
	{
		////////////////////////////////////////////////////////////////////////////
		// Initialization part I - PhreeqC
		////////////////////////////////////////////////////////////////////////////
		UG_LOG("UG4PhreeqC::init_phreeqc - part I: initialization of PhreeqC: ***\n");

		UG_LOG("init_phreeqc: IPhreeqC version: '" << m_IPHreeqc.GetVersionString() << "'\n");

		if (m_PhreeqCDatabase == NULL)
			UG_THROW("init_phreeqc: database    not defined - call 'set_phreeqc_database()'   before!\n");

		if (m_PhreeqCInputfile == NULL)
			UG_THROW("init_phreeqc: input file  not defined - call 'set_phreeqc_inputfile()'  before!\n");

		// Enable printing to the PhreeqC "main" output file and set its name (or
		// leave its default name 'phreeqc.id.out' (id = 0 with only one instance
		// of IPhreeqC; enabling printing can significantly slow down execution
		if (m_printToPhreeqCOutputfile == true) {
			m_IPHreeqc.SetOutputFileOn(true);
			//if (m_verbosity > 8)
			UG_LOG("init_phreeqc: m_IPHreeqc.GetOutputFileOn() = " << (m_IPHreeqc.GetOutputFileOn() ? "ON":"OFF") << " (after setting to \"ON\")\n");
			if (m_PhreeqCOutputfile == NULL) {
				UG_LOG("init_phreeqc: output file not defined (by calling 'set_phreeqc_outputfile()') - take default file name phreeqc.id.out (id = 0 with only one instance of IPhreeqC)!\n");
			} else {
				m_IPHreeqc.SetOutputFileName(m_PhreeqCOutputfile);
			}
		}
		// Note: We do not enable printing to the PhreeqC selected output file
		// (by executing m_IPHreeqc.SetSelectedOutputFileOn(true);) - I doubt
		// its of use / it might even interfere with the SELECTED_OUTPUT
		// mechanism used for the coupling
		
		// load PhreeqC database
		if (m_IPHreeqc.LoadDatabase(m_PhreeqCDatabase) != 0) {
			UG_LOG("init_phreeqc: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Unable to load database '" << m_PhreeqCDatabase << "'!\n");
		}

		// Enable DUMP mechanism (dumping of PhreeqC cell content into string)
		m_IPHreeqc.SetDumpStringOn(true);
		if (m_verbosity > 8)
			UG_LOG("init_phreeqc: m_IPHreeqc.GetDumpStringOn() = " << (m_IPHreeqc.GetDumpStringOn() ? "ON":"OFF") << " (after setting to \"ON\")\n");


		// 1. Run PhreeqC for the first time to process its input file; m_PhreeqCInputfile
		//    is supposed to contain 
		//    * a block 'SOLUTION 0' defining the boundary (inflow) conditions and
		//    * a block 'SOLUTION 1' defining the initial solution (for only one cell).
		//    The block 'SELECTED_OUTPUT' whose execution instructs PhreeqC to output
		//    its result in a (+/-) compact format (i.e. the "selected output") from
		//    which it is possible to extract result data and transfer it into the
		//    transport code is later defined automatically (by method make_selected_output_string()) -
		//    but could probably also be defined already in the input file (not yet tested!).
		UG_LOG("\n1.\n Run PhreeqC input file to set initial conditions\n");
		if (m_IPHreeqc.RunFile(m_PhreeqCInputfile) != 0) {
			UG_LOG("init_phreeqc: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Error executing 'RunFile(" << m_PhreeqCInputfile << ")'!\n");
		}
		if (m_IPHreeqc.GetWarningStringLineCount() > 0) {
			// We are e.g. interested in getting a warning when PhreeqC noticed that
			// its input file tries to load a database on its own (because it is
			// (also) intended for stand-alone usage)
			UG_LOG("init_phreeqc: PhreeqC warning: " << m_IPHreeqc.GetWarningString() << "\n");
		}
		
		// Extract list of PhreeqC components. Note: The following list does not
		// (yet) contain those additional PhreeqC comps ("cb", "H", "O"; at least
		// not for example 11)! 
		std::list<std::string> phreeqc_cmp_list = m_IPHreeqc.ListComponents();

		// Perform some checks
		// (Note: m_IPHreeqc.GetComponentCount()) == phreeqc_cmp_list.size() by definition)
		UG_LOG("init_phreeqc: Check if definitions in PhreeqC's input file '");
		UG_LOG(m_PhreeqCInputfile << "' and those in LUA script coincide:\n");
		UG_LOG("           Number of transported components = '" << m_numTransportedComps);
		UG_LOG("' as defined in PhreeqC's input file ");
		if (m_numTransportedComps == phreeqc_cmp_list.size()) {
			UG_LOG("is matched by that defined in LUA script - OK!\n");
		} else {
			UG_LOG("differ from those defined in LUA script - ERROR!\n");
			UG_LOG("           Number of PhreeqC comps = '" << phreeqc_cmp_list.size()); 
			UG_LOG("' != '" << m_numTransportedComps << "' = number of transported");
			UG_LOG(" comps as defined in LUA script = !??\n");
			UG_LOG("           Names of ug4 comps:");
			for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++)
				UG_LOG("\t'" << m_vUG4TransportedCompNames[cc].c_str() << "'");
			UG_LOG("\n           Names of PhreeqC comps:");
			for(std::list<std::string>::const_iterator it = phreeqc_cmp_list.begin(); it != phreeqc_cmp_list.end(); ++it)
				UG_LOG("\t'" << /*std::setw(8) << */ it->c_str() << "'");
			UG_LOG("\n");
			UG_THROW("Maybe 'setup_pollutants()' was not (yet) executed with correct arguments!\n");
		}

		UG_LOG("           Check if transported components defined in PhreeqC's input file are matched by those defined in LUA script:\n");
		for(std::list<std::string>::const_iterator it = phreeqc_cmp_list.begin(); it != phreeqc_cmp_list.end(); ++it)
		{
			bool found = false;
			UG_LOG("\t\t" << std::setw(8) << it->c_str() << ": ");

			for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++)
			{
				if (it->c_str() == m_vUG4TransportedCompNames[cc]) {
					found = true;
					UG_LOG("defined in LUA script (position: " << cc << ") - OK!\n");
					break;
				}
			}
			if (found == false) {
				UG_LOG("NOT defined in LUA script - ERROR!\n");
				UG_THROW("Please add this component or modify PhreeqC input file accordingly, then rerun ugshell!\n");
			}
		}
		UG_LOG("           Conclusion: Definitions of names and the number of transported components as reactants for PhreeqC coincide!\n");

		/*
// TEST: Define block 'SELECTED_OUTPUT' already in PhreeqC input file instead of construct it in code and run it separately ==> comment the following out
		// 2. Define block 'SELECTED_OUTPUT' and run that string
		UG_LOG("\n2.\n Define and run 'SELECTED_OUTPUT' string\n");
		make_selected_output_string(m_SelectedOutputString); // (in advect.py this is done in function initialize())
		if (m_verbosity > 2) UG_LOG("\n" << m_SelectedOutputString << "\n");
		
		if (m_IPHreeqc.RunString(m_SelectedOutputString.c_str()) != 0) {
			UG_LOG("init_phreeqc: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Error executing 'RunString(\"SELECTED_OUTPUT ...\")'!\n");
		}
		*/

		// 3. Create initial RUN_CELLS string and run it ==> done in init_phreeqc()
		//    (in advect.py this is done in function initialize())
		UG_LOG("\n3.\n Define and run initial 'RUN_CELLS' string\n");
		make_run_string(m_RunCellsString, 0, 1); // only by running cell 0 and 1 together all nec. components are in the selected output!
		UG_LOG(m_RunCellsString << "\n");

		if (m_IPHreeqc.RunString(m_RunCellsString.c_str()) != 0) {
			UG_LOG("init_phreeqc: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Error executing initial RUN_CELLS command!\n");
		}

		// Extract component names, as defined by SELECTED_OUTPUT
		extract_comp_names_from_selected_output(); // this fills m_vAllCompNames in the proper order of keys in PhreeqC's selected output maps!

		UG_LOG("init_phreeqc: Names of all '" << m_vAllCompNames.size() << "' components: ");
		for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
			UG_LOG("\t" << m_vAllCompNames[cc]);
		UG_LOG("\t(" << m_vAllCompNames.size() << " comps in total (as defined in cell 0 and 1))\n");

		// Initialization of ug4-s1t: Create maps holding all concentrations
		//                            per cell in a row.
		//    This corresponds to 4. + 5. in advect_mod.py (function initialize()) - without adding values!
		//    4. Creation of conc dictionary and populating with values by calling get_selected_output
		//    5. Creation and populating with values of inflow and outflow dictionaries.
		// But here only dictionary entries for all keys are defined, and values
		// are added in init_phreeqc()
		
		// Create elements of the map for storing all values (Note: Operator []
		// inserts a new element in the map if the key provided does not match
		// the key of any element in the map!
		UG_LOG("init_phreeqc: Create map elements for all components, holding concentrations for all cells\n");
		std::string key;
		for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
		{
			key = m_vAllCompNames[cc];
			
			m_mUG4InitialValues[key];
			m_mUG4InflowValues[key];
		}

		// Create elements of a map for storing outflow values for each step:
		m_vUG4OutflowCompNames = &m_vUG4TransportedCompNames;
		//m_vUG4OutflowCompNames = &m_vAllCompNames; // get output for all components (24012017); Note: Adapt gnuplot files to the changed output format!
		for (size_t cc = 0; cc < m_vUG4OutflowCompNames->size(); cc++)
		{
			key = (*m_vUG4OutflowCompNames)[cc];
			m_mUG4OutflowValuesOverShifts[key];
		}
		// One additional element for a column that can be used as abscissa in plotting
		m_mUG4OutflowValuesOverShifts["step"];

		// A vector of maps, holding all unknowns of ug4-s1t
		m_vMapOfAllCompValues.resize(m_numCells+1); // plus 1 for an additional cell 0, for realizing inflow conditions
		// If vector is filled with empty maps: 	for (size_t ci = 0; ci <= m_numCells; ++ci) {m_vMapOfAllCompValues.push_back(MapOfNumber());}
		// If m_vMapOfAllCompValues is a map of maps: for (size_t ci = 0; ci <= m_numCells; ++ci) {m_vMapOfAllCompValues[ci];}

// only for ug4-s1t:
//		m_vUG4CellsDumpString.resize(m_numCells+1); // plus 1 for an additional cell 0, for realizing inflow conditions


		// 4. Extract concentrations of cell 0 and 1
		UG_LOG("\n4.\n Extract concentrations by first  call of copy_selected_output_to_ug4s1t ('RUN_CELLS; -cells 0-1' already executed)\n");
		copy_selected_output_to_ug4s1t(0, 1); // this fills m_vMapOfAllCompValues
		if (m_verbosity > 2) {
			UG_LOG("\n4.1 Selected output values as stored in ug4-s1t (map) for cell 0:\n");
			//UG_LOG("   via print_ug4s1t_components_for_cell(0): (TMP)\n");
			//print_ug4s1t_components_for_cell(0);
			//UG_LOG("   via print_ug4_components_in_map_for_keys(m_vMapOfAllCompValues[0], &m_vAllCompNames): (TMP)\n");
			print_ug4_components_in_map_for_keys(m_vMapOfAllCompValues[0], &m_vAllCompNames);

			UG_LOG("\n4.2 Selected output values as stored in ug4-s1t (map) for cell 1:\n");
			//UG_LOG("   via print_ug4s1t_components_for_cell(1): (TMP)\n");
			//print_ug4s1t_components_for_cell(1);
			//UG_LOG("   via print_ug4_components_in_map_for_keys(m_vMapOfAllCompValues[1], &m_vAllCompNames): (TMP)\n");
			print_ug4_components_in_map_for_keys(m_vMapOfAllCompValues[1], &m_vAllCompNames);
		}

		// 5. Extract inflow and initial values
		UG_LOG("\n5.\n Extract inflow and initial from cell 0 and cell 1 resp., set inflow and initial value maps\n");
		m_mUG4InflowValues  = m_vMapOfAllCompValues[0];
		m_mUG4InitialValues = m_vMapOfAllCompValues[1];
		if (m_verbosity > 2) {
			UG_LOG("\n5.1 Inflow values:\n");
			//UG_LOG("   via print_ug4s1t_map_of_numbers(m_mUG4InflowValues): (TMP)\n");
			//print_ug4s1t_map_of_numbers(m_mUG4InflowValues);
			//UG_LOG("   via print_ug4_components_in_map_for_keys(m_mUG4InflowValues, m_vAllCompNames): (TMP)\n");
			print_ug4_components_in_map_for_keys(m_mUG4InflowValues, &m_vAllCompNames);

			UG_LOG("\n5.2 Initial values:\n");
			//UG_LOG("   via print_ug4s1t_map_of_numbers(m_mUG4InitialValues): (TMP)\n");
			//print_ug4s1t_map_of_numbers(m_mUG4InitialValues);
			//UG_LOG("   via print_ug4_components_in_map_for_keys(m_mUG4InitialValues, m_vAllCompNames): (TMP)\n");
			print_ug4_components_in_map_for_keys(m_mUG4InitialValues, &m_vAllCompNames);
		}
		
		// End of former method init_phreeqc_phrq()

		// Initialization part II - ug4 part!
		UG_LOG("UG4PhreeqC::init_phreeqc - part II: initialization of ug4 ***\n");

		// Attach the attachment to the vertices of your grid
		m_grid = *spGridFct->domain()->grid ();

		m_grid.attach_to_vertices(m_aDumpStr);
		m_aaDumpStr.access(m_grid, m_aDumpStr);

		// get world dimension
		m_dim = spGridFct->dim;
		
#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
		// Create output filename - for output in "Gnuplot" format
		std::string filename;
		gnuplot_outfilename(filename, m_GnuplotFileBasename, 0, step);

		//	open file
		FILE* file;
		file = fopen(filename.c_str(), "w");
		if (file == NULL)
			UG_THROW("# init_phreeqc: Cannot print to file.");

		// 	Write to file
		fprintf(file, "# init_phreeqc:\n");
		fprintf(file, "# timestep: %4lu, time = %g \n", step, time);
		fprintf(file, "# Format:\n");
		fprintf(file, "#  'x' \t\t    'y' \t  ");
		for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
		{
			fprintf(file, "  '%s'\t\t", m_vAllCompNames[cc].c_str());
		}
		fprintf(file, "\n");
#endif

		size_t fct;
		bool bUseP1Interpolation = false;
		bool bAllowManyfoldInterpolation = false; // TODO: Get rid of these boolean variables

		UG_LOG("init_phreeqc: Check ug4 fct ids for '" << m_vAllCompNames.size() << "' components:");
		for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
		{
// Copied from Interpolate() - which is intended to handle only one component, while this method should handle all components!
			// Some of this functionality is not properly handled, or commented out (e.g. the block after the comment "skip if function is not defined in subset")
//	get function id of name
			const char *cmp = m_vAllCompNames[cc].c_str();
			fct = spGridFct->fct_id_by_name(cmp);

//	check that function found
			UG_LOG(" '" << cmp << "' (fct id '" << fct << "') -");
			if(fct > spGridFct->num_fct())
				UG_THROW(" not found!? fct = '" << fct << "', spGridFct->num_fct()) = '" << spGridFct->num_fct() << "'\n");
			UG_LOG(" ok");
			
//	check if fast P1 interpolation can be used // TODO: I would guess that checking this for one reactant is enough in context of PhreeqC!?
		// \TODO: This should be improved. Manifold admissible if space continuous
			bUseP1Interpolation = false;
			if(spGridFct->local_finite_element_id(fct).type() == LFEID::LAGRANGE &&
			   spGridFct->local_finite_element_id(fct).order() == 1)
				bUseP1Interpolation = true;
			bAllowManyfoldInterpolation =
				(spGridFct->local_finite_element_id(fct).type() == LFEID::LAGRANGE);
		}
		UG_LOG(" - done!\n");
		
//	create subset group
		m_ssGrp.set_subset_handler( spGridFct->domain()->subset_handler() );
		if(subsets != NULL)
		{
			m_ssGrp.add(TokenizeString(subsets));
			if(!bAllowManyfoldInterpolation)
				if(!SameDimensionsInAllSubsets(m_ssGrp))
					UG_THROW("init_phreeqc: Subsets '"<<subsets<<"' do not have same dimension."
							 "Can not integrate on subsets of different dimensions.");
		}
		else
		{
			//	add all subsets and remove lower dim subsets afterwards
			m_ssGrp.add_all();
			if(!bAllowManyfoldInterpolation)
				RemoveLowerDimSubsets(m_ssGrp);
		}

		if(!bUseP1Interpolation)
			UG_THROW("init_phreeqc: Currently implemented for dofs located on vertices only!");
// Copied from Interpolate() - End

//	domain type and position_type
		typedef typename TGridFunction::domain_type domain_type;
		typedef typename domain_type::position_type position_type;

// get position accessor
		const typename domain_type::position_accessor_type& aaPos
			= spGridFct->domain()->position_accessor();

		std::vector<DoFIndex> ind;
		typename TGridFunction::template dim_traits<0>::const_iterator iterEnd, iter;

		MapOfNumber *conc_for_cell_map;
		
		// loop subsets, for each subset loop vertices, for each vertex loop dofs
		std::vector<size_t> numVerticesPerSubset(m_ssGrp.size());

		UG_LOG("\n8.\n Set initial and inflow values (by copying inflow values on subset 'Inflow', and initial values to the vertices of all other subsets):\n");
#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
		UG_LOG(" init_phreeqc: Write current solution data to file '" << filename.c_str() << "' ...");
#endif
		for (size_t i = 0; i < m_ssGrp.size(); ++i)
		{
			//	get subset index
			const int si = m_ssGrp[i];
			//	skip if function is not defined in subset
//			if(!spGridFct->is_def_in_subset(fct, si)) continue;

			UG_LOG(" Subset '" << m_ssGrp.name(si) << "' (index: " << si << ") -");
#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
			fprintf(file, "# Subset %s (index %4d):\n", m_ssGrp.name(si), si);
#endif
		
			// Choose the map for setting inflow and initial values resp.
			if (strncmp(m_ssGrp.name(si), "Inflowxx", 6) == 0) {
				conc_for_cell_map = &m_mUG4InflowValues;
				UG_LOG("\nTMP. Set inflow values at inflow boundary (subset " << si << ") - TMP\n");
				print_ug4_components_in_map_for_keys(*conc_for_cell_map, &m_vAllCompNames);
			} else {
				conc_for_cell_map = &m_mUG4InitialValues;
				UG_LOG("\nTMP. Set initial values at other subsets (subset " << si << ") - TMP\n");
				print_ug4_components_in_map_for_keys(*conc_for_cell_map, &m_vAllCompNames);
			}
			
			// 	iterate over all elements (which are actually vertices here ...)
			iterEnd = spGridFct->template end<Vertex>(si);
			iter = spGridFct->template begin<Vertex>(si);
			for (; iter != iterEnd; ++iter)
			{
				//	get element (vertex)
				Vertex* vrt = *iter;

				//	print global position
				position_type glob_pos = aaPos[vrt];
#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
				for (int ii = 0; ii < m_dim; ++ii)
					fprintf(file, "%9g \t", glob_pos[ii]);
#endif
				numVerticesPerSubset[si]++;

				if ( (m_verbosity > 4) && (glob_pos[1] == m_evalpoint[1]/*0.01*/) /* && (glob_pos[0] == -6.0)*/ ) { // TMP
					UG_LOG("\n Copy appropriate values for vertex at pos [" << glob_pos[0] << ", " << glob_pos[1] << "] (subset " << si << ")  - TMP (only along center line of the domain)\n");
				} // TMP
				
				// 8. Copy inflow values on subset "Inflow", and initial values to all other vertices/cells
				// loop over all components (and all dofs - only one dof per component currently supposed)
				number val;
				for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
				{
					const char *cmp = m_vAllCompNames[cc].c_str();
					size_t fct = spGridFct->fct_id_by_name(cmp);

					//	get multiindices of element
					spGridFct->dof_indices(vrt, fct, ind);

					// 	loop all dofs
					for (size_t i = 0; i < ind.size(); ++i)
					{
						//	extract value from map ...
						val = (*conc_for_cell_map)[m_vAllCompNames[cc]];
						// ... and assign it to the ug4 dof ...
						DoFRef(*spGridFct, ind[i]) = val;
						// ... then print it into file
#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
						fprintf(file, "%10g \t", val);
#endif
						// ... and also to the shell / log file - TMP
						if ( (m_verbosity > 9) && (glob_pos[1] == 0.01) ) { // TMP
							 UG_LOG("\t" << m_vAllCompNames[cc] << " :\t" << std::scientific << val << " (via iterating over cmp names)\n");// TMP
						} // TMP
	
					}
				} // loop over all components - END
#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
				fprintf(file, "\n");
#endif

				// 9. Create DUMP string and execute it, store DUMP string for current vertex
				make_dump_string(m_DumpString, 1, 0, false); // 1st int: cell index, 2nd int: step; boolean: iff dump to file!
				if (m_IPHreeqc.RunString(m_DumpString.c_str()) != 0) {
					UG_LOG("\ninit_phreeqc: PhreeqC error when executing 'm_IPHreeqc.RunString(m_DumpString.c_str())'");
					UG_LOG(" for vertex at pos [" << glob_pos[0] << ", " << glob_pos[1] << "] (subset " << m_ssGrp.name(si) << " (index " << si << "))\n");
					UG_LOG("PhreeqC error message: " << m_IPHreeqc.GetErrorString());
					UG_LOG("\n# Content of 'm_aaDumpStr[vrt].c_str()':\n");
					UG_LOG(m_aaDumpStr[vrt].c_str());
					UG_THROW("Error executing 'RunString(\"DUMP ...\")'!\n");
				}
				m_aaDumpStr[vrt] = m_IPHreeqc.GetDumpString();

				// Extract values of last "cell" (outflow values - only transported components)
				// from map m_vMapOfAllCompValues - can be printed by print_outflow():
				// TODO: Generalize condition for "middle of outflow subset"
				//if ( (strcmp(m_ssGrp.name(si), "Outflow") == 0) && (glob_pos[1] == 0.01) )
				if ( (glob_pos[0] == m_evalpoint[0]) && (glob_pos[1] == m_evalpoint[1]) ) {
					UG_LOG("init_phreeqc: extract values for vertex at eval point [" << glob_pos[0] << ", " << glob_pos[1] << "] (subset " << si << ")  - (TMP):\n");
					extract_outflow_values_of_cell(*conc_for_cell_map, m_vUG4OutflowCompNames, 0); // 1 = cell number; 0 = step 0 - initial condition
				}

			} // end loop over vertices
		} // end loop over subsets

		// Check: Number of vertices per subset processed:
		if (m_verbosity > -1) {
			UG_LOG("init_phreeqc: Number of vertices per subset processed:\n");
			for (size_t ss = 0; ss < m_ssGrp.size(); ++ss)
				UG_LOG("\t Subset" << std::setw(12) << m_ssGrp.name(m_ssGrp[ss]) << "' (index: " << m_ssGrp[ss] << "): " << std::setw(6) << numVerticesPerSubset[m_ssGrp[ss]] << "\n");
		}

#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
		fclose(file);
#endif
		UG_LOG("Initialization done!\n");

	} // End of init_phreeqc (former: init_phreeqc_ug4())

	////////////////////////////////////////////////////////////////////////////
	// Call PhreeqC as a postprocess after each time step
	////////////////////////////////////////////////////////////////////////////
	//	Run method (used as postprocess routine)
	void call_phreeqc(TGridFunction* spGridFct,
						  const char* subsets,
						  size_t step,
						  number time)
	{

		if (m_verbosity > 4) {
			UG_LOG("call_phreeqc: do reactions after time step " << step << " \n");
		}

#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
		// Create output filename - for output in "Gnuplot" format
		std::string filename;
		gnuplot_outfilename(filename, m_GnuplotFileBasename, 0, step);

		//	open file
		FILE* file;
		file = fopen(filename.c_str(), "w");
		if (file == NULL)
			UG_THROW("# call_phreeqc: Cannot print to file.");

		// 	Write to file
		fprintf(file, "# call_phreeqc:\n");
		fprintf(file, "# timestep: %4lu, time = %g \n", step, time);
		fprintf(file, "# Format:\n");
		fprintf(file, "#  'x' \t\t    'y' \t  ");
		for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
		{
			fprintf(file, "  '%s'\t\t", m_vAllCompNames[cc].c_str());
		}
		fprintf(file, "\n");
#endif
		//size_t fct;

//	domain type and position_type
		typedef typename TGridFunction::domain_type domain_type;
		typedef typename domain_type::position_type position_type;

// get position accessor
		const typename domain_type::position_accessor_type& aaPos
			= spGridFct->domain()->position_accessor();

		std::vector<DoFIndex> ind;
		typename TGridFunction::template dim_traits<0>::const_iterator iterEnd, iter;

		MapOfNumber *conc_for_cell_map = &m_vMapOfAllCompValues[1];
		
		// loop subsets, for each subset loop vertices, for each vertex loop dofs
		std::vector<size_t> numVerticesPerSubset(m_ssGrp.size());
		 
#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
		UG_LOG(" call_phreeqc: Write current solution data to file '" << filename.c_str() << "' ...");
#endif
		for (size_t ss = 0; ss < m_ssGrp.size(); ++ss)
		{
			//	get subset index
			const int si = m_ssGrp[ss];
			//	skip if function is not defined in subset
//			if(!spGridFct->is_def_in_subset(fct, si)) continue;

#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
			fprintf(file, "# Subset %s (index: %4d):\n", m_ssGrp.name(si), si);
#endif

			// 	iterate over all elements (which are actually vertices here ...)
			iterEnd = spGridFct->template end<Vertex>(si);
			iter = spGridFct->template begin<Vertex>(si);

			// Unclear: Is it correct to compute reactions at inflow boundaries? I guess it does not harm but its unnecessary.

			for (; iter != iterEnd; ++iter)
			{
				//	get element (vertex)
				Vertex* vrt = *iter;

				//	print global position
				position_type glob_pos = aaPos[vrt];
#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
				for (int ii = 0; ii < m_dim; ++ii)
					fprintf(file, "%9g \t", glob_pos[ii]);
#endif
				numVerticesPerSubset[si]++;
				
				if ( (m_verbosity > 4) && (glob_pos[1] == m_evalpoint[1]/*0.01*/) && (glob_pos[0] == -6.0) ) { // TMP
					UG_LOG("\n Do reactions for vertex at pos [" << glob_pos[0] << ", " << glob_pos[1] << "] (subset " << si << ") - TMP\n");
					UG_LOG("1.1 get and execute dump string 'm_aaDumpStr[vrt].c_str()' of vertex (stored as attachment):\n");
					UG_LOG(m_aaDumpStr[vrt].c_str() << "\n");
				}
				
				// 1.   Transfer solution data ug4 ==> PhreeqC:
				// 1.1 get and execute dump string of vertex (stored as attachment)
				if (m_IPHreeqc.RunString(m_aaDumpStr[vrt].c_str()) != 0) {
					UG_LOG("\ncall_phreeqc: PhreeqC error when executing 'm_IPHreeqc.RunString(m_DumpString.c_str())'");
					UG_LOG(" for vertex at pos [" << glob_pos[0] << ", " << glob_pos[1] << "] (subset " << m_ssGrp.name(si) << " (index " << si << "))\n");
					UG_LOG("PhreeqC error message: " << m_IPHreeqc.GetErrorString());
					UG_LOG("\n# Content of 'm_aaDumpStr[vrt].c_str()' (stored as attachment):\n");
					UG_LOG(m_aaDumpStr[vrt].c_str());
					UG_THROW("Error executing 'RunString(\"DUMP ...\")'!\n");
				}

				// 1.2 construct block SOLUTION_MODIFY from current ug4 solution values -
				// 1st loop over all components (and all dofs - only one dof per component currently supposed)
				// to collect values in a map ...
				for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
				{
					const char *cmp = m_vAllCompNames[cc].c_str();
					size_t fct = spGridFct->fct_id_by_name(cmp);

					//	get multiindices of element
					spGridFct->dof_indices(vrt, fct, ind);

					// 	loop all dofs
					for (size_t i = 0; i < ind.size(); ++i)
						(*conc_for_cell_map)[m_vAllCompNames[cc]] = DoFRef(*spGridFct, ind[i]);
				} // 1st loop over all components - END
		
				// ... used by make_solution_modify_string() to create the
				// SOLUTION_MODIFY string for current vertex/cell ...
				std::string modify_and_run_str;
				make_solution_modify_string(modify_and_run_str, 1, 1); // 1st int: PhreeqC cell index: 1 - we have only one PhreeqC cell!
			                                                           // 2nd int: ug4 cell index
				// ... and run string
				make_run_string(m_RunCellsString,   1); // 1 - we have only one PhreeqC cell!
				modify_and_run_str.append(m_RunCellsString);

				if ( (m_verbosity > 4) && (glob_pos[1] == m_evalpoint[1]/*0.01*/) && (glob_pos[0] == -6.0) ) { // TMP
					UG_LOG("\n1.2 modify_and_run_str:\n");
					UG_LOG("<quote>\n");
					UG_LOG("\n"); // (additional new line for easier comparison)
					UG_LOG(modify_and_run_str << "\n");
					UG_LOG("</quote>\n");
				}

				// 2.  do reactions by executing SOLUTION_MODIFY and run string
				//     to set SOLUTION of our "working" cell (running SOLUTION_MODIFY
				//     actually belongs to the transfer ug4 ==> PhreeqC)
				if (m_IPHreeqc.RunString(modify_and_run_str.c_str()) != 0) {
					UG_LOG("\ncall_phreeqc: PhreeqC error when executing 'm_IPHreeqc.RunString(modify_and_run_str.c_str())'");
					UG_LOG(" for vertex at pos [" << glob_pos[0] << ", " << glob_pos[1] << "] (subset " << m_ssGrp.name(si) << " (index " << si << "))\n");
					UG_LOG("PhreeqC error message: " << m_IPHreeqc.GetErrorString());
					UG_LOG("\n# Content of 'm_aaDumpStr[vrt].c_str()' (cell content of previous time step):\n");
					UG_LOG(m_aaDumpStr[vrt].c_str());
					UG_LOG("\n# Content of 'modify_and_run_str' (components after transport):\n");
					UG_LOG(modify_and_run_str);
					UG_THROW("Error executing 'RunString(\"SOLUTION_MODIFY ... RUN_CELLS; -cells 1\")'!\n");
				}
		
				// 3. Transfer result values from PhreeqC back to ==> ug4:
				// 3.1 Execute copy_selected_output_to_ug4()
				copy_selected_output_to_ug4s1t(1); // this fills m_vMapOfAllCompValues
				if ( (m_verbosity > 4) && (glob_pos[1] == m_evalpoint[1]/*0.01*/) && (glob_pos[0] == -6.0) ) { // TMP
					UG_LOG("  call_phreeqc: conc after  reaction, step " << step << " \n");
					//print_ug4s1t_components_for_cell(1);
					//print_ug4_components_in_map_for_keys(m_vMapOfAllCompValues[1], &m_vAllCompNames); // commented out here because print out is now done directly after setting ug4 vals
				}
				// 3.2 Extract values from PhreeqC's selected output:
				//     2nd loop over all components
				number val;
				for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
				{
					const char *cmp = m_vAllCompNames[cc].c_str();
					size_t fct = spGridFct->fct_id_by_name(cmp);
					//	get multiindices of element
					spGridFct->dof_indices(vrt, fct, ind);

					// 	loop all dofs
					for (size_t i = 0; i < ind.size(); ++i)
					{
						val = (*conc_for_cell_map)[m_vAllCompNames[cc]];
						//	set value ...
						DoFRef(*spGridFct, ind[i]) = val;
						// ... and print it to file
#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
						fprintf(file, "%10g \t", val);
#endif
						// ... and also to shell / log file - TMP
						if ( (m_verbosity > 4) && (glob_pos[1] == m_evalpoint[1]/*0.01*/) && (glob_pos[0] == -6.0) ) { // TMP
							 UG_LOG("\t" << m_vAllCompNames[cc] << " :\t" << std::scientific << val << " (via iterating over cmp names)\n");// TMP
						} // TMP
					}
				} // 2nd loop over all components - END
#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
				fprintf(file, "\n");
#endif

				// 3.3 Update dump string (and store it back into attachment),
				//      i.e. store new PhreeqC cell content into it, for next time step:
				if (m_IPHreeqc.RunString(m_DumpString.c_str()) != 0) {
					UG_LOG("\ncall_phreeqc: PhreeqC error when executing 'm_IPHreeqc.RunString(m_DumpString.c_str())' (update dump string)");
					UG_LOG(" for vertex at pos [" << glob_pos[0] << ", " << glob_pos[1] << "] (subset " << m_ssGrp.name(si) << " (index " << si << "))\n");
					UG_LOG("PhreeqC error message: " << m_IPHreeqc.GetErrorString());
					UG_LOG("\n# Content of 'm_aaDumpStr[vrt].c_str()':\n");
					UG_LOG(m_aaDumpStr[vrt].c_str());
					UG_THROW("Error executing 'RunString(\"DUMP ...\")'!\n");
				}
				m_aaDumpStr[vrt] = m_IPHreeqc.GetDumpString();
		
				if ( (m_verbosity > 4) && (glob_pos[1] == m_evalpoint[1]/*0.01*/) && (glob_pos[0] == -6.0) ) { // TMP
					UG_LOG("\n Updated  dump string for vertex at pos [" << glob_pos[0] << ", " << glob_pos[1] << "] (subset " << si << ") - TMP\n");
					UG_LOG(m_aaDumpStr[vrt].c_str() << "\n");
				}
				
				// Extract values of last "cell" (outflow values - only transported components)
				// from map m_vMapOfAllCompValues - can be printed by print_outflow():
				// TODO: Generalize condition for "middle of outflow subset"
				//if ( (strcmp(m_ssGrp.name(si), "Outflow") == 0) && (glob_pos[1] == 0.01) )
				if ( (glob_pos[0] == m_evalpoint[0]) && (glob_pos[1] == m_evalpoint[1]) ) {
					UG_LOG("call_phreeqc: extract values for vertex at eval point [" << glob_pos[0] << ", " << glob_pos[1] << "] (subset " << si << ")  - (TMP):\n");
					extract_outflow_values_of_cell(*conc_for_cell_map, m_vUG4OutflowCompNames, step); // 1 = cell number; 0 = step 0 - initial condition - TMP: Doubling of output
				}

			} // loop over vertices in subset - END
		} // loop over subsets - END

		// Check: Number of vertices per subset processed:
		if (m_verbosity > 3) {
			UG_LOG("call_phreeqc: Number of vertices per subset processed:\n");
			for (size_t ss = 0; ss < m_ssGrp.size(); ++ss)
				UG_LOG("\t Subset" << std::setw(12) << m_ssGrp.name(m_ssGrp[ss]) << "' (index: " << m_ssGrp[ss] << "): " << std::setw(6) << numVerticesPerSubset[m_ssGrp[ss]] << "\n");
		}

#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
		fclose(file);
#endif
		UG_LOG(" done!\n");

	} // End of call_phreeqc()

	//	TMP: Postprocess method to be called instead of call_phreeqc() that just
	//  prints the solution values (in Gnuplot format) along the center line of
	//  the "Example 11" domain - without calling PhreeqC!
	//  Quickhack - its just a simplified copy of call_phreeqc()
	void call_print(TGridFunction* spGridFct,
						  const char* subsets,
						  size_t step,
						  number time)
	{

		if (m_verbosity > 4) {
			UG_LOG("call_print: do reactions after time step " << step << " \n");
		}

#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
		// Create output filename - for output in "Gnuplot" format
		std::string filename;
		gnuplot_outfilename(filename, m_GnuplotFileBasename, 0, step);

		//	open file
		FILE* file;
		file = fopen(filename.c_str(), "w");
		if (file == NULL)
			UG_THROW("# call_print: Cannot print to file.");

		// 	Write to file
		fprintf(file, "# call_print:\n");
		fprintf(file, "# timestep: %4lu, time = %g \n", step, time);
		fprintf(file, "# Format:\n");
		fprintf(file, "#  'x' \t\t    'y' \t  ");
		for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
		{
			fprintf(file, "  '%s'\t\t", m_vAllCompNames[cc].c_str());
		}
		fprintf(file, "\n");
#endif

//	domain type and position_type
		typedef typename TGridFunction::domain_type domain_type;
		typedef typename domain_type::position_type position_type;

// get position accessor
		const typename domain_type::position_accessor_type& aaPos
			= spGridFct->domain()->position_accessor();

		std::vector<DoFIndex> ind;
		typename TGridFunction::template dim_traits<0>::const_iterator iterEnd, iter;

		MapOfNumber *conc_for_cell_map = &m_vMapOfAllCompValues[1];
		
		// loop subsets, for each subset loop vertices, for each vertex loop dofs
		std::vector<size_t> numVerticesPerSubset(m_ssGrp.size());
		 
#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
		UG_LOG(" call_print: Write current solution data to file '" << filename.c_str() << "' ...");
#endif
		for (size_t ss = 0; ss < m_ssGrp.size(); ++ss)
		{
			//	get subset index
			const int si = m_ssGrp[ss];
			//	skip if function is not defined in subset
//			if(!spGridFct->is_def_in_subset(fct, si)) continue;

#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
			fprintf(file, "# Subset %s (index: %4d):\n", m_ssGrp.name(si), si);
#endif

			// 	iterate over all elements (which are actually vertices here ...)
			iterEnd = spGridFct->template end<Vertex>(si);
			iter = spGridFct->template begin<Vertex>(si);

			for (; iter != iterEnd; ++iter)
			{
				//	get element (vertex)
				Vertex* vrt = *iter;

				//	print global position
				position_type glob_pos = aaPos[vrt];
#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
				for (int ii = 0; ii < m_dim; ++ii)
					fprintf(file, "%9g \t", glob_pos[ii]);
#endif
				numVerticesPerSubset[si]++;
				
				if ( (m_verbosity > 4) && (glob_pos[1] == m_evalpoint[1]/*0.01*/) /*&& (glob_pos[0] == -6.0)*/ ) { // TMP
					UG_LOG("\n Print current solution: Process vertex at pos [" << glob_pos[0] << ", " << glob_pos[1] << "] (subset " << si << ") - TMP\n");
				}
				// Get current ug4 solution values -
				// 1st loop over all components (and all dofs - only one dof per component currently supposed)
				// to collect values in a map ...
				for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
				{
					const char *cmp = m_vAllCompNames[cc].c_str();
					size_t fct = spGridFct->fct_id_by_name(cmp);

					//	get multiindices of element
					spGridFct->dof_indices(vrt, fct, ind);

					// 	loop all dofs
					for (size_t i = 0; i < ind.size(); ++i)
						(*conc_for_cell_map)[m_vAllCompNames[cc]] = DoFRef(*spGridFct, ind[i]);
				} // 1st loop over all components - END

				// Extract values of last "cell" (outflow values - only transported components)
				// from map m_vMapOfAllCompValues - can be printed by print_outflow():
				// TODO: Generalize condition for "middle of outflow subset"
				//if ( (strcmp(m_ssGrp.name(si), "Outflow") == 0) && (glob_pos[1] == 0.01) )
				if ( (glob_pos[0] == m_evalpoint[0]) && (glob_pos[1] == m_evalpoint[1]) ) {
					UG_LOG("call_print: extract values for vertex at eval point [" << glob_pos[0] << ", " << glob_pos[1] << "] (subset " << si << ")  - (TMP):\n");
					extract_outflow_values_of_cell(*conc_for_cell_map, m_vUG4OutflowCompNames, step); // 1 = cell number; 0 = step 0 - initial condition - TMP: Doubling of output
				}

			} // loop over vertices in subset - END
		} // loop over subsets - END

		// Check: Number of vertices per subset processed:
		if (m_verbosity > 3) {
			UG_LOG("call_print: Number of vertices per subset processed:\n");
			for (size_t ss = 0; ss < m_ssGrp.size(); ++ss)
				UG_LOG("\t Subset" << std::setw(12) << m_ssGrp.name(m_ssGrp[ss]) << "' (index: " << m_ssGrp[ss] << "): " << std::setw(6) << numVerticesPerSubset[m_ssGrp[ss]] << "\n");
		}

#ifdef _WRITE_GNUPLOT_FILE_PER_TIMESTEP_
		fclose(file);
#endif
		UG_LOG(" done!\n");

	} // End of call_print()
	
	
	////////////////////////////////////////////////////////////////////////////
	// A simple advection algorithm - advect by shifting content of each cell
	// one cell to the right - only along the center line of the column!
	////////////////////////////////////////////////////////////////////////////
	
	/*
	int ug4_advection_step(TGridFunction* spGridFct,
						  const char* subsets,
						  size_t step,
						  number time)
	{
		UG_LOG("   ug_advection_step:!\n");
		// Do advection step by simply shifting values from left to right

		// Idea: Find vertices by coordinates along a line through the middle of the column - is there a function/method to accomplish this?
		// Maybe FindVertexByCoordiante(), defined in vertex_util.cpp?
		// Vertex* FindVertexByCoordiante(vector3& coord, VertexIterator iterBegin, VertexIterator iterEnd,	Grid::VertexAttachmentAccessor<APosition>& aaPos)
		// Or a function to get domain info at least, maybe UGXFileInfo::parse_file() in file_io_ugx.cpp
		// E.g. for "Example 11" column with 40 cells/vertices:

		number x_l;
		number x_r;
		number y_m;
		size_t nXElems_0;
		int    numRefs;

		// grids/channel_0.08x0.02_20-quads.ugx (Example 11):
		x_l       =   0.0;
		x_r       =   0.08;
		y_m       =   0.001;
		nXElems_0 =  20;
		numRefs   =   1;

		// grids/channel_20x5_20-quads_normalized.ugx (Weimar Simplest; 03023017):
		x_l       = -10.0;
		x_r       = +10.0;
		y_m       =   0.0;
		nXElems_0 =  10;
		numRefs   =   2;

		// grids/phreeqc_weimar_quasi1D.ugx (Weimar Simplest; 12022017):
		x_l       =   0.0;
		x_r       = +20.0;
		y_m       =   0.25;
		nXElems_0 =  64;
		numRefs   =   0;

		// grids/phreeqc_weimar_quasi1D_Triangle.ugx (Weimar Simplest; 14022017) - 256 triangles in total; 32 "rectangular boxes" in x direction, nodes not at a straight line :
		
		//x_l       =   0.0;
		//x_r       = +20.0;
		//y_m       =   0.5;
		//nXElems_0 =  32;
		//numRefs   =   0;
	
		
		size_t nVerticesInXDir = nXElems_0 * (1 << numRefs) + 1; // Example 11: 41      for 1 ref; Weimar Simplest: 11 vertices for 0, 21 vertices for 1, 41    for 2 refs 
		number Delta_x = (x_r - x_l) / (nVerticesInXDir - 1);    // Example 11: 0.002 m for 1 ref; Weimar Simplest:   2 m       for 0,  1 m        for 1, 0.5 m for 2 refs
		
//	domain type and position_type
		typedef typename TGridFunction::domain_type domain_type;
		typedef typename domain_type::position_type position_type;

// get position accessor
		const typename domain_type::position_accessor_type& aaPos
			= spGridFct->domain()->position_accessor();

		std::vector<DoFIndex> ind;
		typename TGridFunction::template dim_traits<0>::const_iterator iterEnd, iter;

		//MapOfNumber *conc_for_cell_map = &m_vMapOfAllCompValues[1];
		
		// Find vertices along a line through the ("Example 11") column (of 40 cells/vertices),
		std::vector<Vertex*> vVertexList(nVerticesInXDir, NULL);
		for (size_t ci = 0; ci < nVerticesInXDir; ++ci)
		{
			vector2 coord(x_l + ci*Delta_x, y_m);
			
		// loop subsets, for each subset loop vertices
		for (size_t ss = 0; ss < m_ssGrp.size(); ++ss)
		{
			//	get subset index
			const int si = m_ssGrp[ss];

			// 	iterate over all elements (which are actually vertices here ...)
			iterEnd = spGridFct->template end<Vertex>(si);
			iter = spGridFct->template begin<Vertex>(si);

			for (; iter != iterEnd; ++iter)
			{
				//	get element (vertex)
				Vertex* vrt = *iter;

				//	get global position
				position_type glob_pos = aaPos[vrt];
				
				number distSq = VecDistanceSq(coord, glob_pos);

				if(distSq < 1.0e-6) {
					UG_LOG("Cell " << ci << " at point [" << coord[0] << ", " << coord[1] << "]: vertex at [" << glob_pos[0] << ", " << glob_pos[1] << "] (subset " << si << ") found - (TMP):\n");
					vVertexList[ci] = vrt;
					break;
				}
					
			} // loop over vertices in subset - END
		} // loop over subsets - END
	
		} // loop over x coordinate - END
		UG_LOG("   ug_advection_step: loop over x coordinate finished!\n");
		
		if (m_verbosity > -1) UG_LOG("   ug_advection_step, step  " << step << " : shift one cell to the right ...");
		// shift values from let to right:
		std::vector<DoFIndex> indMinus1;
		for (size_t ci = nVerticesInXDir-1; ci > 0 ; --ci) {
			if (m_verbosity > 8) UG_LOG("   Copy cell " << ci-1 << " to cell " << ci << "\n");
			//m_vMapOfAllCompValues[ci] = m_vMapOfAllCompValues[ci-1];

			//	get element (vertex)
			Vertex* vrt       = vVertexList[ci];
			Vertex* vrtMinus1 = vVertexList[ci-1];

			for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
			{
				const char *cmp = m_vAllCompNames[cc].c_str();
				size_t fct = spGridFct->fct_id_by_name(cmp);
				//	get multiindices of element
				spGridFct->dof_indices(vrt, fct, ind);
				spGridFct->dof_indices(vrtMinus1, fct, indMinus1);

				// 	loop all dofs
				for (size_t i = 0; i < ind.size(); ++i)
					DoFRef(*spGridFct, ind[i]) = DoFRef(*spGridFct, indMinus1[i]);
			} // loop over all components - END
		}

		// Apply inflow condition on very first (left) vertex in column:
		UG_LOG("   Apply inflow condition to vertex at x = 0.0\n");
		for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
		{
			const char *cmp = m_vAllCompNames[cc].c_str();
			size_t fct = spGridFct->fct_id_by_name(cmp);
			//	get multiindices of element
			spGridFct->dof_indices(vVertexList[0], fct, ind);

			// 	loop all dofs
			for (size_t i = 0; i < ind.size(); ++i)
				DoFRef(*spGridFct, ind[i]) = m_mUG4InflowValues[m_vAllCompNames[cc]];
		} // loop over all components - END
		
		UG_LOG(" done!\n");

		return 0;
	} // End of ug4_advection_step()
	 */
	
//private:
//protected:
};



}

#endif /* __UG4_PHREEQC_H__ */
