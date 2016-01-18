/*
 * phreeqc_reaction_v2.h
 *
 *  Created on: 20.11.2015
 *      Author: Ingo Heppner
 *      Purpose: Second version that resembles the way PhreeqC was coupled to r3t:
 *               1. The PhreeqC module consists of only one cell; that
 *               2. is processed in s1t_advection_step ever and ever again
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
1. PhreeqC is initialized by executing its input file
2. PhreeqC's "SELECTED_OUTPUT" block is constructed using the names of the components ("pollutants") transported by ug4, as defined in the LUA script.
3. Before each call of PhreeqC's "RUN_CELLS ..." string a block "SOLUTION_MODIFY" is constructed using ug3-s1t solution values, with which the PhreeqC cell is updated.
4. After each call of PhreeqC's "RUN_CELLS ..." string the result is copied back to ug4-s1t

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

#ifndef __PHREEQC_REACTION_H__
#define __PHREEQC_REACTION_H__

// Include IPhreeqC header
#include  "IPhreeqc.hpp"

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

namespace ug{


template <typename TAlgebra>
class PhreeqCReaction  //: public IReaction???<TAlgebra>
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

	// files and names
	const char* m_database;
	const char* m_inputfile;
	const char* m_outputfile;
	const char* m_problemname;

	// Members for an implementation of "ug4-s1t-phreeqc" - a "simple 1-D transport" (s1t)
	// coupled with PhreeQc, based on ug4 - but not using its dof's, as a proof of concept:
	// Containers holding names and values of components
	KeyVector            m_vUG4TransportedCompNames; // Defined by LUA script that defines the whole simulation
	KeyVector            m_vAllCompNames;   // Names of transported components plus additional PhreeqC comps ("cb", "H", "O", added by PhreeqC (at least for example 11))
	VecOfMaps            m_mAllCompValues;  // Component values per cell as a map, stored in a vector for all cells 
	MapOfNumber          m_mUG4InflowValues;
	MapOfNumber          m_mUG4InitialValues;
	const KeyVector*     m_vUG4OutflowCompNames;   // Names of components whose values should be extracted as outflow
	MapOfVectorOfNumbers m_mUG4OutflowValuesOverShifts;
	VecOfStrings         m_vUG4CellsDumpString; // a vector storing EXCHANGE (and may be further PhreeqC reactants) in raw format for each UG4 cell
	
	// Some strings that are executed via IPhreeqC's 'RunString()' method (they are currently
	// created and cleared immediately after usage - need not necessarily be members)
	std::string m_SelectedOutputString;
	std::string m_RunCellsString;
	std::string m_CopyString;
	std::string m_DumpString; // a single dump string used for constructing a DUMP string
	
	// Some numbers
	int m_verbosity;
	size_t m_numCells;
	size_t m_numTransportedComps;

public:

	PhreeqCReaction() :
		m_database(NULL),
		m_inputfile(NULL),
		m_outputfile(NULL),
		m_problemname(NULL),
		m_verbosity(0)
	{

	};

	virtual ~PhreeqCReaction() {
	};

	//	Name of this class
	virtual const char* name() const {return "PhreeqCReaction";}

	// Some methods for a "basic problem init":
	//	Set PhreeqC database
	void set_database(const char* file) {
		UG_LOG("PhreeqCReaction:set_database:    Database    '" << file << "' chosen!\n");
		m_database = file;
	}

	//	Set PhreeqC input file
	void set_inputfile(const char* file) {
		UG_LOG("PhreeqCReaction:set_inputfile:   Input file  '" << file << "' chosen!\n");
		m_inputfile = file;
	}
	
	//	Set PhreeqC output file
	void set_outputfile(const char* file) {
		UG_LOG("PhreeqCReaction:set_outputfile:  Output file '" << file << "' chosen!\n");
		m_outputfile = file;
	}

	//	Set PhreeqC problem name
	void set_problemname(const char* name) {
		UG_LOG("PhreeqCReaction:set_problemname: Problem name '" << name << "' chosen!\n");
		m_problemname = name;
	}

	//	Set names of PhreeqC's reactants that are transported by ug4 ("pollutants"
	//  in reminiscence to the corresponding config file of good ol' RNT). These
	//  names must match the names defined in the SOLUTION blocks of PhreeqC's
	//  input file (this is checked in s1t_setup()).
	void set_pollutants(const char* name) {
		// get PhreeqC pollutants / reactants
		std::string compsString(name);
		TokenizeString(compsString, m_vUG4TransportedCompNames, ',');
		if(m_vUG4TransportedCompNames.empty())
		{
			UG_THROW("PhreeqCReaction:set_pollutants: Huh - no transported components as reactants for PhreeqC defined???");
			return;
		} else {
			UG_LOG("PhreeqCReaction:set_pollutants: Transported components as defined in LUA script:");
			for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++)
			{
				UG_LOG("\t'" << m_vUG4TransportedCompNames[cc].c_str() << "'");
			}
			UG_LOG("\n");
		}

		m_numTransportedComps = m_vUG4TransportedCompNames.size();

	}

	//	Set verbosity level
	void set_verbosity(int verblevel) {
		UG_LOG("PhreeqCReaction:set_verbosity: Set verbosity level to '" << verblevel << "'!\n");
		m_verbosity = verblevel;
	}

// Some helper methods	
	void gnuplot_outfilename(std::string& nameOut, std::string nameIn, int si, int step)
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
	

////////////////////////////////////////////////////////////////////////////////
// init_phreeqc_candidate - this function is intended as a template for init_phreeqc - or a more general setup method
////////////////////////////////////////////////////////////////////////////////

/**
 * This method transfers a grid function from ug4 to PhreeqC and vice versa on a vertex loop.
 * Thus, it can only be used if all degrees of freedom are located in the vertices only (e.g. P1
 * finite elements).
 *
 * @param[in] spGridFct					grid function
 * @param[in] subsets					names of subsets where components have to be transferred
 * @param[in] step						step - only for output
 * @param[in] time						time point - only for output
 */
	template <typename TGridFunction>
	void init_phreeqc_candidate(SmartPtr<TGridFunction> spGridFct,
								const char* subsets,
								size_t step,
								number time)
	{

		// Create output filename - for output in "Gnuplot" format
		std::string filename;
		gnuplot_outfilename(filename, m_problemname, 0, step);

		//	open file
		FILE* file;
		file = fopen(filename.c_str(), "w");
		if (file == NULL)
			UG_THROW("# init_phreeqc_candidate: Cannot print to file.");

		// 	Write to file
		fprintf(file, "# init_phreeqc_candidate:\n");
		fprintf(file, "# timestep: %4lu, time = %g \n", step, time);
		fprintf(file, "# Format:\n");
		fprintf(file, "# 'x' \t 'y' \t");
		for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++)
		{
			fprintf(file, "'%s'\t", m_vUG4TransportedCompNames[cc].c_str());
		}
		fprintf(file, "\n");

		size_t fct;
		bool bUseP1Interpolation = false;
		bool bAllowManyfoldInterpolation = false; // TODO: Get rid of these boolean variables

		UG_LOG("init_phreeqc_candidate: Check for components:");
		for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++)
		{
// Copied from Interpolate() - which is intended to handle only one component, while this method should handle all components!
			// Some of this functionality is not properly handled, or commented out (e.g. the block after the comment "skip if function is not defined in subset")
//	get function id of name
			const char *cmp = m_vUG4TransportedCompNames[cc].c_str();
			fct = spGridFct->fct_id_by_name(cmp);

//	check that function found
			UG_LOG(" '" << cmp << "' ...");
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
		UG_LOG("\n");
		
//	create subset group
		SubsetGroup ssGrp(spGridFct->domain()->subset_handler());
		if(subsets != NULL)
		{
			ssGrp.add(TokenizeString(subsets));
			if(!bAllowManyfoldInterpolation)
				if(!SameDimensionsInAllSubsets(ssGrp))
					UG_THROW("init_phreeqc_candidate: Subsets '"<<subsets<<"' do not have same dimension."
							 "Can not integrate on subsets of different dimensions.");
		}
		else
		{
			//	add all subsets and remove lower dim subsets afterwards
			ssGrp.add_all();
			if(!bAllowManyfoldInterpolation)
				RemoveLowerDimSubsets(ssGrp);
		}

		if(!bUseP1Interpolation)
			UG_THROW("init_phreeqc_candidate: Currently implemented for dofs located on vertices only!");
// Copied from Interpolate() - End

//	domain type and position_type
		typedef typename TGridFunction::domain_type domain_type;
		typedef typename domain_type::position_type position_type;

// get position accessor
		const typename domain_type::position_accessor_type& aaPos
			= spGridFct->domain()->position_accessor();

		std::vector<DoFIndex> ind;
		typename TGridFunction::template dim_traits<0>::const_iterator iterEnd, iter;

		// loop subsets
		UG_LOG(" init_phreeqc_candidate: Write PhreeqC data to file '" << filename.c_str() << "' ...");
		for (size_t i = 0; i < ssGrp.size(); ++i)
		{
			//	get subset index
			const int si = ssGrp[i];

			//	skip if function is not defined in subset
//			if(!spGridFct->is_def_in_subset(fct, si)) continue;

			fprintf(file, "# Subset index: %4d:\n", si);
		
			// 	iterate over all elements (which are actually vertices here ...)
			iterEnd = spGridFct->template end<Vertex>(si);
			iter = spGridFct->template begin<Vertex>(si);
			for (; iter != iterEnd; ++iter)
			{
				//	get element (vertex)
				Vertex* vrt = *iter;

				//	print global position
				position_type glob_pos = aaPos[vrt];
				int dim = 2; // TODO: Set this value correctly!
				for (int ii = 0; ii < dim; ++ii)
					fprintf(file, "%g \t", glob_pos[ii]);
			
				// loop all components, then all dofs
				number val;
				for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++)
				{
					const char *cmp = m_vUG4TransportedCompNames[cc].c_str();
					fct = spGridFct->fct_id_by_name(cmp);
					//	get multiindices of element
					spGridFct->dof_indices(vrt, fct, ind);

					//	print values at position
					// 	loop all dofs
					for (size_t i = 0; i < ind.size(); ++i)
					{
						//	get value
						val = DoFRef(*spGridFct, ind[i]);
						fprintf(file, "%g \t", val);
						//UG_LOG(val << "\t");
					}
				}
				fprintf(file, "\n");
			}
		}
		UG_LOG(" done!\n");
		fclose(file);

		
	} // End of init_phreeqc_candidate()

	//	Init method
	bool init_phreeqc() {
		UG_LOG("PhreeqCReaction:init_phreeqc: Please implement me!\n");
		UG_LOG("Using database '" << m_database << "'!\n");

		//init_phreeqc_candidate(spGridFct, "Ca", NULL, 0.0):
		return true;
	}

	//	Run method (used as postprocess routine)
	bool call_phreeqc() {
		UG_LOG("PhreeqCReaction:call_phreeqc: Please implement me!\n");
		UG_LOG("Using database '" << m_database << "'!\n");
		return true;
	}

	//	Proof of concept routine: Solve a stand-alone problem of PhreeqC - writes all output into shell
	int solve_example(void)
	{
  
		if (m_database == NULL)
			UG_THROW("solve_example: database   not defined - call 'set_database()'  before!\n");

		if (m_IPHreeqc.LoadDatabase(m_database) != 0) {
			UG_LOG("solve_example: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Unable to load database '" << m_database << "'!\n");
		}
  
		m_IPHreeqc.AccumulateLine("TITLE Example 2.--Temperature dependence of solubility");
		m_IPHreeqc.AccumulateLine("                  of gypsum and anhydrite             ");
		// Test: Führt Ein Typo wie "SOLTION" statt "SOLUTION" zu einem Fehler? Antwort: Nein
		if (m_IPHreeqc.AccumulateLine("SOLUTION 1 Pure water                                 ") != 0) std::cout << "Fehler in phreeqc_example: " << m_IPHreeqc.GetErrorString() << std::endl;;
		m_IPHreeqc.AccumulateLine("        pH      7.0                                   ");
		m_IPHreeqc.AccumulateLine("        temp    25.0                                  ");
		m_IPHreeqc.AccumulateLine("EQUILIBRIUM_PHASES 1                                  ");
		m_IPHreeqc.AccumulateLine("        Gypsum          0.0     1.0                   ");
		m_IPHreeqc.AccumulateLine("        Anhydrite       0.0     1.0                   ");
		m_IPHreeqc.AccumulateLine("REACTION_TEMPERATURE 1                                ");
		m_IPHreeqc.AccumulateLine("        25.0 75.0 in 51 steps                         ");
		m_IPHreeqc.AccumulateLine("SELECTED_OUTPUT                                       ");
		m_IPHreeqc.AccumulateLine("        -file   ex2.sel                               ");
		m_IPHreeqc.AccumulateLine("        -temperature                                  ");
		m_IPHreeqc.AccumulateLine("        -si     anhydrite  gypsum                     ");
		m_IPHreeqc.AccumulateLine("END                                                   ");
  
		if (m_IPHreeqc.RunAccumulated() != 0) {
			UG_LOG("solve_example: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Error executing 'RunAccumulated()'!\n");
		}
  
		VAR v;
		::VarInit(&v);
  
		std::cout << "selected-output:" << std::endl;
		for (int i = 0; i < m_IPHreeqc.GetSelectedOutputRowCount(); ++i) {
			for (int j = 0; j < m_IPHreeqc.GetSelectedOutputColumnCount(); ++j) {
				if (m_IPHreeqc.GetSelectedOutputValue(i, j, &v) == VR_OK) {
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
		return 0;
	}

	// A second proof of concept, using M_IPHreeqc::RunFile - TODO: Write output into PhreeqC output file instead of the shell!
	int run_phreeqc_standalone(void)
	{
  
		if (m_database == NULL)
			UG_THROW("run_phreeqc_standalone: database   not defined - call 'set_database()'  before!\n");
		
		if (m_inputfile == NULL)
			UG_THROW("run_phreeqc_standalone: input file not defined - call 'set_inputfile()' before!\n");
		
		if (m_outputfile == NULL)
			UG_THROW("run_phreeqc_standalone: output file not defined - call 'set_outputfile()' before!\n");
		
		if (m_IPHreeqc.LoadDatabase(m_database) != 0) {
			UG_LOG("run_phreeqc_standalone: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Unable to load database '" << m_database << "'!\n");
		}

		if (m_IPHreeqc.RunFile(m_inputfile) != 0) {
			UG_LOG("run_phreeqc_standalone: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Error executing 'RunFile(" << m_inputfile << ")'!\n");
		}
  
		VAR v;
		::VarInit(&v);
  
		std::cout << "selected-output:" << std::endl;
		for (int i = 0; i < m_IPHreeqc.GetSelectedOutputRowCount(); ++i) {
			for (int j = 0; j < m_IPHreeqc.GetSelectedOutputColumnCount(); ++j) {
				if (m_IPHreeqc.GetSelectedOutputValue(i, j, &v) == VR_OK) {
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
		return 0;
	}

	/*********************************************************************************
	   Methods for an implementation of a "ug4-s1t-phreeqc" (s1t: simple 1-D transport)
	   for testing / proof of concept of the ug4-PhreeqC coupling (in the LUA script
	   they must be used together with the above methods for defining a PhreeqC database
	   and PhreeqC input file; see d3f_app/artificial/test_phreeqc_plugin.lua). 
	**********************************************************************************/
	////////////////////////////////////////////////////////////////////////////////
	// Some helper methods
	////////////////////////////////////////////////////////////////////////////////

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
	void make_selected_output_string(std::string& stringOut)
	{
		stringOut.clear();

		std::stringstream ss;
		ss << "SELECTED_OUTPUT\n";
		ss << "    -reset false\n"; 
		ss << "USER_PUNCH\n";
		ss << "    -headings    cb    H    O    ";
		for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++) {
			ss << m_vUG4TransportedCompNames[cc] << "\t";
		}
		ss << "\n";

		// charge balance, H, and O - 'TOT()', 'TOTMOL()' etc. are specific
		// functions defined for a BASIC interpreter built into PhreeqC, see
		// http://wwwbrr.cr.usgs.gov/projects/GWC_coupled/phreeqc/phreeqc3-html/phreeqc3-54.htm,
		// table 8. 'TOT()' returns moles per kilogram water (mol/kgw, i.e. molality),
		// whereas 'TOTMOLE()' returns moles.
		ss << "10   w = TOT(\"water\")\n";
		ss << "20   PUNCH CHARGE_BALANCE, TOTMOLE(\"H\"), TOTMOLE(\"O\")\n";

		// All other elements
		int lineno = 30;
		for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++) {
			ss << lineno << "   PUNCH w*TOT(\"" << m_vUG4TransportedCompNames[cc] << "\")\n";
			lineno += 10;
		}

		//	append to string
		stringOut.append(ss.str());
	}

	// Build DUMP data block for output (dumping) of PhreeqC results for any
	// reactant in the RAW format, so that the PreeqC state regarding these
	// quantities can be transferred between PhreeqC and ug4.
	//
	// ASSUMPTION (affirmed so far): Dumping of "SOLUTION" data is not necessary -
	// its state is transferred via the "selected output" mechanism!
	//
	// Improvements:
	// * Add possibility to dump also other PhreeqC reactants (SURFACE;
	// EQUILIBRIUM_PHASES etc.), ideally dependent of what is found in
	// PhreeqC's input file.
	void make_dump_string(std::string& stringOut, size_t cell, size_t step, bool toFile)
	{
		std::string filename;

		if (toFile == true) {
			std::string tmp_str;
			tmp_str = m_problemname;
			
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
		//ss << "-solution "             << cell << "\n"; // omitting dumping "SOLUTION" produces nearly identical results for example 11!
		ss << "-exchange "             << cell << "\n";
		//ss << "-equilibrium_phases "   << cell << "\n"; // not yet tested; make it configurable
		//ss << "-gas_phase "            << cell << "\n"; // not yet tested; make it configurable
		//ss << "-surface "              << cell << "\n"; // not yet tested; make it configurable
		//ss << "-solid_solution "       << cell << "\n"; // not yet tested; make it configurable
		ss << "END\n";

		//	append to string
		stringOut.append(ss.str());
	}

	// Build COPY blocks
	void make_copy_string(std::string& stringOut, size_t cell0, size_t cell1)
	{
		stringOut.clear();

		std::stringstream ss;
		ss << "COPY solution 1 " << cell0 << "-" << cell1 << "\n";
		ss << "COPY exchange 1 " << cell0 << "-" << cell1 << "\n";
		ss << "END\n";

		//	append to string
		stringOut.append(ss.str());
	}

	// SOLUTION_MODIFY blocks contains all components, plus charge balance (cb), H and O
	void make_solution_modify_string(std::string& stringOut, size_t phrqc_cell, size_t ug4_cell)
	{
		stringOut.clear();

		MapOfNumber *conc_for_cell_map = &m_mAllCompValues[ug4_cell];

		// Define new solution composition for cell 'ug4_cell' from ug4-s1t conc values
		number val_cb = (*conc_for_cell_map)["cb"];
		number val_H  = (*conc_for_cell_map)["H"];
		number val_O  = (*conc_for_cell_map)["O"];

		std::stringstream ss;
		ss << "SOLUTION_MODIFY " << phrqc_cell   << "\n";
		ss << "   -cb      "     << val_cb       << "\n"; 
		ss << "   -total_h "     << val_H        << "\n"; 
		ss << "   -total_o "     << val_O        << "\n"; 
		ss << "   -totals  "     << "\n"; 

		// Totals are only transported components:
		for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++) {
			number cmp_val = (*conc_for_cell_map)[m_vUG4TransportedCompNames[cc]];
			ss << "            " << m_vUG4TransportedCompNames[cc] << "\t" << cmp_val << "\n";
		}

		//	append to string
		stringOut.append(ss.str());

	}

	void print_ug4s1t_map_of_numbers(const MapOfNumber &conc_map)
	{
		for (MapOfNumber::const_iterator it = conc_map.begin(); it != conc_map.end(); ++it)
			UG_LOG("\t" << it->first << " :\t" << std::scientific << it->second << " (via map iterator)\n");
	}
	
	void print_ug4s1t_components_for_cell(size_t ug4_cell)
	{
		UG_LOG("Selected output values as stored in ug4-s1t (map) for cell " << ug4_cell);
		UG_LOG(" (" << m_mAllCompValues.size() << " cells in total (including cell 0):\n");

		print_ug4s1t_map_of_numbers(m_mAllCompValues[ug4_cell]);
		
		// a second time, by iterating over component names
		MapOfNumber *conc_for_cell_map = &(m_mAllCompValues[ug4_cell]);
		for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++) {
			number cmp_val = (*conc_for_cell_map)[m_vAllCompNames[cc]];
			UG_LOG("\t" << m_vAllCompNames[cc] << " :\t" << std::scientific << cmp_val << " (via iterating over cmp names)\n");
		}
	}

	void print_ug4s1t_transported_components_for_cell(size_t ug4_cell)
	{
		UG_LOG("Selected output values as stored in ug4-s1t (map) for cell " << ug4_cell << " - access via m_vUG4TransportedCompNames as keys (i.e. only transported components):\n");

		MapOfNumber *conc_for_cell_map = &m_mAllCompValues[ug4_cell];
		for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++) {
			number cmp_val = (*conc_for_cell_map)[m_vUG4TransportedCompNames[cc]];
			UG_LOG("\t" << m_vUG4TransportedCompNames[cc] << " :\t" << std::scientific << cmp_val << " (via iterating over cmp names)\n");
		}
	}

	void extract_outflow_values(size_t ug4_cell, size_t step, const KeyVector* keys)
	{
		
		std::string key;
		for (size_t cc = 0; cc < keys->size(); cc++) {

			key = (*keys)[cc];
			
			number val = (m_mAllCompValues[ug4_cell])[key];
			m_mUG4OutflowValuesOverShifts[key].push_back(val);
		}
		m_mUG4OutflowValuesOverShifts["step"].push_back(step);
	}

	// Method that extracts PhreeqC's output and copy it to ug4-s1t data structures
	void extract_comp_nams_from_selected_output(void)
	{
		VAR v;
		::VarInit(&v);

		// First row of PhreeqC's selected output should always contain the component
		// names - which are used as keys.
		// All other rows should contain molalities for all components (one per column)
		// specified in the previously defined and executed SELECTED_OUTPUT string.
		// So there should be no need to check if there is a column for each component
		// in PhreeqC's selected output!

		// ASSUMPTION (affirmed so far): Extraction of keys can be done only once
		// (by calling this method in s1t_setup(). In addition the order of reactants
		// w.r.t. output columns does apparently not change.

		size_t nCols = m_IPHreeqc.GetSelectedOutputColumnCount();
		for (size_t j = 0; j < nCols; ++j) {
			if (m_IPHreeqc.GetSelectedOutputValue(0, j, &v) == VR_OK) {
				//if (v.type == TT_STRING) // appears to be not necessary - values in the very first row should always be strings!
					m_vAllCompNames.push_back(v.sVal);
			}
			::VarClear(&v);
		} // end extracting keys
	}

	// The following method is central in transferring solution data between
	// PhreeqC and ug4-s1t: It extracts PhreeqC SOLUTION date from PhreeqC's
	// "selected output" and transfers it into ug4-s1t's m_mAllCompValues maps.
	//
	// Improvements: If its a performance bottle neck call it for only one PhreeqC cell
	// (get rid of the 'ug4_cellx' parameters and the "if (ug4_cell0 == ug4_cell1)"
	// condition).
	void copy_selected_output_to_ug4s1t(size_t ug4_cell0, size_t ug4_cell1, size_t shift)
	{
		if (m_verbosity > 8) UG_LOG("copy_selected_output_to_ug4s1t: Range = [" << ug4_cell0 << ", " << ug4_cell1 << "]\n");
		
		VAR v;
		::VarInit(&v);

		// Bring PhreeqC's selected output in a proper form for ug4-s1t:
		// For each cell in the specified range of cells construct a dictionary
		// where component names are keys, and values are molality values.
		
		// First row should always contain the component names - which are used as keys.
		// All other rows should contain molalities for all components (one per column)
		// specified in the previously defined and executed SELECTED_OUTPUT string.
		// So there should be no need to check if there is a column for each component
		// in PhreeqC's selected output!

		// UNCLEAR: Do we need a conversion from molalities to concentrations? By changing
		//          the corresponding definition in make_selected_output_string()?
		//          At least not in ug4-s1t since ug4-s1t uses the same units as PhreeqC
		//          for these quantities in the moment.

		size_t nCols = m_IPHreeqc.GetSelectedOutputColumnCount();
		if (nCols != m_vAllCompNames.size())
			UG_THROW("copy_selected_output_to_ug4s1t: Number of columns in selected output = '" << nCols << "' does not match number of all components!?\n");
		size_t nRows = m_IPHreeqc.GetSelectedOutputRowCount();
		size_t row_start = ug4_cell0 + 1;
		size_t row_end   = ug4_cell1 + 1;
		
		if (ug4_cell0 == ug4_cell1) { // quick and ugly
			row_start = 1;
			row_end = 1;
		}

		if (row_start < 1 || row_end >= nRows + 1) {
			UG_LOG("copy_selected_output_to_ug4s1t: row_start = " << row_start << " or row_end = " << row_end << " out of range!\n");
		}
		if (m_mAllCompValues.size() != m_numCells + 1)
			UG_LOG("copy_selected_output_to_ug4s1t: m_mAllCompValues.size() = " << m_mAllCompValues.size() << " != " << m_numCells+1 << " (cells in total, including cell 0)!?\n");
		
		if (m_verbosity > 2) UG_LOG("copy_selected_output_to_ug4s1t: row_start = " << row_start << ", row_end = " << row_end << "; number of rows = " << nRows << ", number of cols = " << nCols <<"\n");

		KeyVector key;
		/*
		// Check if order of reactants w.r.t. output columns changes from time step
		// to time step ==> Result: No! That was not to be expected anyway - the
		// order of reactants should be given by the "selected output string" that
		// is defined only once
		for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
		{
			if (m_vAllCompNames[cc] != key[cc]) {
				UG_LOG("cc " << cc << ": m_vAllCompNames[" << cc << "] = '" << m_vAllCompNames[cc] << "' != '");
				UG_LOG(key[cc] << "' = key[" << cc << "] (col name in selected output)!??\n");
			}
		}
		*/
		
		// All other rows contain molalities of all components ==> Store that data in a
		// temporary vector. A simple 1-D vector is sufficient if one loops
		// through cols first:
		//std::vector<number> tmp_conc(row_end-row_start+1);
		for (size_t ri = row_start; ri <= row_end; ++ri) {
			if (m_verbosity > -1) UG_LOG("   extract selected output for row " << ri << " (cell " << ri-1 << ") ...");
			MapOfNumber         tmp_conc_map;
			//if (m_verbosity > 6) UG_LOG("Selected output values while extracting - &(tmp_conc):\t" << &(tmp_conc_map) << " (value pointers, shift " << shift << ")\n");
			for (size_t j = 0; j < nCols; ++j) {
				if (m_verbosity > 6) UG_LOG("Col " << j << " (" << key[j] << "): \t");
				if (m_IPHreeqc.GetSelectedOutputValue(ri, j, &v) == VR_OK) {
					if (v.type == TT_DOUBLE) { // if should be not necessary - values in the next rows should always be doubles
						if (m_verbosity > 6) UG_LOG("" << std::scientific << v.dVal << "\t");
						tmp_conc_map[key[j]] = v.dVal; // UNCLEAR: Does key.push_back() preserves order w.r.t. column indices?
					}
				}
				::VarClear(&v);
			}
			if (m_verbosity > 6) UG_LOG("\n");
			if (ug4_cell0 == ug4_cell1)
				m_mAllCompValues[ug4_cell0] = tmp_conc_map;
			else
				m_mAllCompValues[ri-1] = tmp_conc_map;
			if (m_verbosity > -1) UG_LOG(" done!\n");
		}

		if (m_verbosity > -1) UG_LOG("copy_selected_output_to_ug4s1t - END!\n");
	} // end of copy_selected_output_to_ug4s1t

	void s1t_fprintf_outflow(size_t step)
	{
		std::stringstream ss;

		// Create output filename - for output in "Gnuplot" format
		std::string filename;
		gnuplot_outfilename(filename, m_problemname, m_numCells, step);


		//	open file
		FILE* file;
		file = fopen(filename.c_str(), "w");
		if (file == NULL)
			UG_THROW("# s1t_fprintf_outflow: Cannot print to file.");

		UG_LOG("s1t_fprintf_outflow: Print outflow values to file '" << filename << "' ...");
		// 	Write to file
		fprintf(file, "# Outflow values printed by 's1t_fprintf_outflow()':\n");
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
		//UG_LOG("s1t_fprintf_outflow: nShifts = " << nShifts << "\n");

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
		
	} // End of s1t_fprintf_outflow()

	////////////////////////////////////////////////////////////////////////////////
	// Setup for PhreeqC (parts) and ug4-s1t - PhreeqC setup is completed in s1t_initialize() - could be united into one method!
	////////////////////////////////////////////////////////////////////////////////
	int s1t_setup(int n_cells)
	{
		// Basic setup for s1t ("transport code"); basic setup for PhreeqC
		m_numCells = n_cells;
		UG_LOG("*** s1t_setup: ***\n")
		UG_LOG("Setting up a 1-D column of '" << m_numCells << "' cells (cells 1 - " << m_numCells << ", plus one additional cell 0, for realizing inflow conditions).\n");

		if (m_database == NULL)
			UG_THROW("s1t_setup: database   not defined - call 'set_database()'  before!\n");

		if (m_inputfile == NULL)
			UG_THROW("s1t_setup: input file not defined - call 'set_inputfile()' before!\n");

		if (m_outputfile == NULL)
			UG_THROW("s1t_setup: output file not defined - call 'set_outputfile()' before!\n");

		// load PhreeqC database
		if (m_IPHreeqc.LoadDatabase(m_database) != 0) {
			UG_LOG("s1t_setup: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Unable to load database '" << m_database << "'!\n");
		}


		// 1. Run PhreeqC for the first time to process its input file; m_inputfile
		//    is supposed to contain 
		//    * a block 'SOLUTION 0' defining the boundary (inflow) conditions and
		//    * a block 'SOLUTION 1' defining the initial solution (for only one cell).
		//    The block 'SELECTED_OUTPUT' is defined separately - but could probably
		//    be defined in the input file.
		UG_LOG("\n1.\n Run PhreeqC input file to set initial conditions\n");
		if (m_IPHreeqc.RunFile(m_inputfile) != 0) {
			UG_LOG("s1t_setup: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Error executing 'RunFile(" << m_inputfile << ")'!\n");
		}
		// Extract list of PhreeqC components. Note: The following list does not (yet)
		// contain those additional PhreeqC comps ("cb", "H", "O", at least for ex 11)! 
		std::list<std::string> phreeqc_cmp_list = m_IPHreeqc.ListComponents();

		// Perform some checks
		// (Note: m_IPHreeqc.GetComponentCount()) == phreeqc_cmp_list.size() by definition)
		UG_LOG("s1t_setup: Check if definitions in PhreeqC's input file '");
		UG_LOG(m_inputfile << "' and those in LUA script coincide:\n");
		UG_LOG("           Number of transported components = '" << m_numTransportedComps);
		UG_LOG("' as defined in PhreeqC's input file ");
		if (m_numTransportedComps == phreeqc_cmp_list.size()) {
			UG_LOG("is matched by that defined in LUA script - OK!\n");
		} else {
			UG_LOG("differ from those defined in LUA script - ERROR!\n");
			UG_LOG("           Number of PhreeqC comps = '" << phreeqc_cmp_list.size()); 
			UG_LOG("' != '" << m_numTransportedComps << "' = number of transported");
			UG_LOG(" comps as defined in LUA script = !??\n");
			UG_THROW("Maybe 'setup_pollutants()' was not (yet) executed with correct arguments!\n");
		}

		UG_LOG("           Check if transported components defined in PhreeqC's input file are matched by those defined in LUA script:\n");
		for(std::list<std::string>::const_iterator it = phreeqc_cmp_list.begin(); it != phreeqc_cmp_list.end(); ++it)
		{
			bool found = false;
			UG_LOG("\t\t" << it->c_str() << ": ");

			for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++)
			{
				if (it->c_str() == m_vUG4TransportedCompNames[cc]) {
					found = true;
					UG_LOG("defined in LUA script - OK!\n");
					break;
				}
			}
			if (found == false) {
				UG_LOG("NOT defined in LUA script - ERROR!\n");
				UG_THROW("Please add this component or modify PhreeqC input file accordingly, then rerun ugshell!\n");
			}
		}
		UG_LOG("          Conclusion: Definitions of names and the number of transported components as reactants for PhreeqC coincide!\n");

		// 2. Define block 'SELECTED_OUTPUT' and run that string
		UG_LOG("\n2.\n Define and run 'SELECTED_OUTPUT' string\n");
		make_selected_output_string(m_SelectedOutputString); // (in advect.py this is done in function initialize())
		if (m_verbosity > 2) UG_LOG("\n" << m_SelectedOutputString << "\n");
		
		if (m_IPHreeqc.RunString(m_SelectedOutputString.c_str()) != 0) {
			UG_LOG("s1t_setup: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Error executing 'RunString(\"SELECTED_OUTPUT ...\")'!\n");
		}

		// 3. Create initial RUN_CELLS string and run it ==> done in s1t_initialize()
		//    (in advect.py this is done in function initialize())
		UG_LOG("\n3.\n Define and run initial 'RUN_CELLS' string\n");
		make_run_string(m_RunCellsString, 0, 1);
		UG_LOG(m_RunCellsString << "\n");

		if (m_IPHreeqc.RunString(m_RunCellsString.c_str()) != 0) {
			UG_LOG("s1t_initialize: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Error executing initial RUN_CELLS command!\n");
		}

		// Extract component names, as defined by SELECTED_OUTPUT
		UG_LOG("Size of m_vAllCompNames before extract_comp_nams_from_selected_output(): " << m_vAllCompNames.size() << "\n");
		extract_comp_nams_from_selected_output(); // this fills m_vAllCompNames in the proper order of keys in PhreeqC's selected output maps!

		UG_LOG("Size of m_vAllCompNames after  extract_comp_nams_from_selected_output(): " << m_vAllCompNames.size() << "\n");
			
/* The following should be obsolete now:
		// Copy component names to vector holding all component names (used as keys
		// for accessing maps later) and add additional components, as found in PhreeqC's
		// selected output - TODO: Does these additional components depend on the specific problem?
		for (size_t cc = 0; cc < m_vUG4TransportedCompNames.size(); cc++)
			m_vAllCompNames.push_back(m_vUG4TransportedCompNames[cc]);
		m_vAllCompNames.push_back("cb");
		m_vAllCompNames.push_back("H");
		m_vAllCompNames.push_back("O");
*/
		UG_LOG("s1t_setup: Names of all components: ");
		for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
			UG_LOG("\t" << m_vAllCompNames[cc]);
		UG_LOG("\n");

		// Initialization of ug4-s1t: Create maps holding all concentrations
		//                            per cell in a row.
		//    This corresponds to 4. + 5. in advect_mod.py (function initialize()) - without adding values!
		//    4. Creation of conc dictionary and populating with values by calling get_selected_output
		//    5. Creation and populating with values of inflow and outflow dictionaries.
		// But here only dictionary entries for all keys are defined, and values
		// are added in s1t_initialize()
		
		// Create elements of the map for storing all values (Note: Operator []
		// inserts a new element in the map if the key provided does not match
		// the key of any element in the map!
		UG_LOG("s1t_setup: Create map elements for all components, holding concentrations for all cells\n");
		std::string key;
		for (size_t cc = 0; cc < m_vAllCompNames.size(); cc++)
		{
			key = m_vAllCompNames[cc];
			
			//m_mAllCompValues[key]; // Will be done below for second version!
			m_mUG4InitialValues[key];
			m_mUG4InflowValues[key];
		}

		// Create elements of a map for storing outflow values for each step:
		m_vUG4OutflowCompNames = &m_vUG4TransportedCompNames;
		for (size_t cc = 0; cc < m_vUG4OutflowCompNames->size(); cc++)
		{
			key = (*m_vUG4OutflowCompNames)[cc];
			m_mUG4OutflowValuesOverShifts[key];
		}
		// One additional element for a column that can be used as abscissa in plotting
		m_mUG4OutflowValuesOverShifts["step"];

		// For second version with PhreeqC called only for one cell we use a vector of maps:
		m_mAllCompValues.resize(n_cells+1); // plus 1 for an additional cell 0, for realizing inflow conditions
		// If vector is filled with empty maps: 	for (size_t ci = 0; ci <= m_numCells; ++ci) {m_mAllCompValues.push_back(MapOfNumber());}
		// If m_mAllCompValues is a map of maps: for (size_t ci = 0; ci <= m_numCells; ++ci) {m_mAllCompValues[ci];}

		m_vUG4CellsDumpString.resize(n_cells+1); // plus 1 for an additional cell 0, for realizing inflow conditions
		
		return 0;
	} // End of s1t_setup()

	// Initialization of PhreeqC; initial values copied over to ug4-s1t
	int s1t_initialize(void)
	{
		UG_LOG("*** s1t_initialize: ***\n");
		
		// 4. Extract concentrations - dictionaries already created in s1t_setup()
		UG_LOG("\n4.\n Extract concentrations by first  call of copy_selected_output_to_ug4s1t ('RUN_CELLS; -cells 0-1' already executed)\n");
		copy_selected_output_to_ug4s1t(0, 1,-1); // last parm -1 = "init 1"
		if (m_verbosity > 2) {
			print_ug4s1t_components_for_cell(0);
			print_ug4s1t_components_for_cell(1);
		}

		// 5. Extract inflow and initial values - dictionary entries already created in s1t_setup()
		UG_LOG("\n5.\n Extract inflow and initial from cell 0 and cell 1 resp., set inflow and initial value maps\n");
		m_mUG4InflowValues  = m_mAllCompValues[0];
		m_mUG4InitialValues = m_mAllCompValues[1];
		if (m_verbosity > 2) {
			UG_LOG("\n5.1\nInflow values:\n");
			print_ug4s1t_map_of_numbers(m_mUG4InflowValues);
			UG_LOG("\n5.2\nInitial values:\n");
			print_ug4s1t_map_of_numbers(m_mUG4InitialValues);
		}
		
/*
		// 6. Create and run 'task' string (in advect.py this is done in function initialize())
		UG_LOG("\n6.\n Define and run 'task_str' string with initial condition, 'COPY', 'RUN_CELLS' and 'SELECTED_OUTPUT' commands\n");
		// First part is content of PhreeqC input file (as used for making "initial conditions")
		std::string task_str;

		std::stringstream ss;
		//std::ifstream myfile(m_inputfile); // adding content of input file to the task string appears to be not necessary (only small differences)!
		//ss << myfile.rdbuf();
		ss << "\n";

		// Create COPY string and second RUN_CELLS string - UNCLEAR: Is copying necessary now? Is execution of that whole task_str necessary??
		make_copy_string(m_CopyString,    1, m_numCells);
		make_run_string(m_RunCellsString, 1, m_numCells);

		// Put everything together
		ss << m_CopyString.c_str();
		ss << m_RunCellsString.c_str();
		//ss << "\n";
		//ss << m_SelectedOutputString.c_str(); // adding block SELECTED_OUTPUT appears to be not necessary (identical results (if only this block is commented out))

		// ... and finally build task_str and run it
		task_str.append(ss.str());

		if (m_verbosity > 2) {
			UG_LOG("\ntask_str:\n");
			UG_LOG("<quote>\n");
			UG_LOG(task_str);
			UG_LOG("\n"); // additional new line for comparison
			UG_LOG("</quote>\n");
		}
		if (m_IPHreeqc.RunString(task_str.c_str()) != 0) {
			UG_LOG("s1t_initialize: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Error executing task string with initial condition, 'COPY', 'RUN_CELLS' and 'SELECTED_OUTPUT' commands!\n");
		}


		// 7. Extract concentrations again
		UG_LOG("\n7.\n Extract concentrations by second call of copy_selected_output_to_ug4s1t ('task_str' string already executed)\n");
		copy_selected_output_to_ug4s1t(0, 1, 0); // last parm 0 = "init 2" - TODO: Necessary? Maximally for cells 0 and 1 - since values of cells 2 - m_numCells are overwritten in step 8.
		if (m_verbosity > 2) {
			print_ug4s1t_components_for_cell(0);
			print_ug4s1t_components_for_cell(1);
		}
*/
		// 8. Copy initial values to all other cells
		UG_LOG("\n8.\n Set initial values (by copying initial values to all other cells):\n");
		for (size_t ci = 2; ci <= m_numCells; ++ci) {
			m_mAllCompValues[ci] = m_mUG4InitialValues;
		}

		// Create DUMP string and execute it, store DUMP string for each cell in the column
		m_IPHreeqc.SetDumpStringOn(true); // necessary to enable dumping to string
		if (m_verbosity >8)
			UG_LOG("s1t_setup: m_IPHreeqc.GetDumpStringOn() = " << (m_IPHreeqc.GetDumpStringOn() ? "ON":"OFF") << " (after setting to \"ON\")\n");

		make_dump_string(m_DumpString, 1, 0, false); // 1st int: cell index, 2nd int: step; boolean: iff dump to file!
		if (m_IPHreeqc.RunString(m_DumpString.c_str()) != 0) {
			UG_LOG("s1t_setup: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
			UG_THROW("Error executing 'RunString(\"DUMP ...\")'!\n");
		}
		for (size_t ci = 1; ci <= m_numCells; ++ci) {
			m_vUG4CellsDumpString[ci] = m_IPHreeqc.GetDumpString();
		}
		
		// Check
		/*
		if (m_verbosity > 2) {
			UG_LOG("s1t_initialize: Content of m_mAllCompValues after initialization:\n");
			print_ug4s1t_components_for_cell(0);
			//UG_LOG("s1t_initialize: Content of m_mAllCompValues after initialization - only transported components:\n");
			//print_ug4s1t_transported_components_for_cell(0);
		}
		*/
		
		// Extract values of last cell (outflow values - only transported components)
		// from map m_mAllCompValues - can be printed by s1t_fprintf_outflow():
		extract_outflow_values(m_numCells, 0, m_vUG4OutflowCompNames); // 0 = step 0 - initial condition

		//UG_LOG("s1t_initialize: First line of outflow output (TMP):\n");
		//s1t_fprintf_outflow(0);
		
		return 0;
	} // End of s1t_initialize()
	
	////////////////////////////////////////////////////////////////////////////////
	// A simple advection algorithm - by shifting content of each cell one cell
	// to the right
	////////////////////////////////////////////////////////////////////////////////
	int s1t_advection_step(size_t step)
	{
		// Do advection step by simply shifting values from left to right
		if (m_verbosity > -1) UG_LOG("   s1t_advection_step, step  " << step << " : shift one cell to the right ...");
		for (size_t ci = m_numCells; ci > 1 ; --ci) {
			if (m_verbosity > 8) UG_LOG("   Copy cell " << ci-2 << " to cell " << ci -1 << "\n");
			m_mAllCompValues[ci] = m_mAllCompValues[ci-1];
		}
		// Apply inflow condition:
		m_mAllCompValues[1] = m_mUG4InflowValues;
		UG_LOG(" done!\n");

		// Do reaction step for each cell
		for (size_t ci = 1; ci <= m_numCells; ++ci)
		{
			if (m_verbosity > -1) UG_LOG("   process cell " << ci << "...\n");

			if (m_verbosity > 4) {
				UG_LOG("advect_step: conc before  reaction, step " << step << " \n");
				print_ug4s1t_components_for_cell(ci);
			}

			// NOTE: If we use only one PhreeqC cell for doing reactions for every ug4-s1t cells, without the following step exchangers are not correctly considered!!!
			// Run dump string for cell 'ci' to restore PhreeqC cell content (including EXCHANGE etc. entities) of previous step ...
			if (m_IPHreeqc.RunString(m_vUG4CellsDumpString[ci].c_str()) != 0) {
				UG_LOG("s1t_advection_step: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
				UG_THROW("Error executing 'RunString(\"DUMP ...\")'!\n");
			}

			// ... and then overwrite SOLUTION entities via SOLUTION_MODIFY:
			// copy solution concentrations from ug4/s1t ==> PhreeqC via SOLUTION_MODIFY 
			// Construct block SOLUTION_MODIFY for current cell ...
			std::string modify_str;
			make_solution_modify_string(modify_str, 1, ci); // 1st int: PhreeqC cell index - now there is only one actice PhreeqC cell, 2nd int: ug4 cell index!

			make_run_string(m_RunCellsString,   1); // now there is only one actice PhreeqC cell!
			modify_str.append(m_RunCellsString);

			if (m_verbosity > -1) {
				UG_LOG("\nmodify_str:\n");
				UG_LOG("<quote>\n");
				UG_LOG("\n"); // additional new line for comparison
				UG_LOG(modify_str << "\n");
				UG_LOG("</quote>\n");
			}
			if (m_IPHreeqc.RunString(modify_str.c_str()) != 0) {
				UG_LOG("s1t_advection_step: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
				UG_THROW("Error executing 'RunString(\"SOLUTION_MODIFY ...\")'!\n");
			}
		
			// Transfer concentration values from PhreeqC back to ==> s1t
			// get selected output, return conc values
			copy_selected_output_to_ug4s1t(ci, ci, step); // now there is only one row of solution data in selected output!
			if (m_verbosity > 4) {
				UG_LOG("advect_step: conc after  reaction, step " << step << " \n");
				print_ug4s1t_components_for_cell(ci);
			}

			// Finally update DUMP string (i.e. store new PhreeqC cell content into it) for next step:
			if (m_IPHreeqc.RunString(m_DumpString.c_str()) != 0) {
				UG_LOG("s1t_advection_step: PhreeqC error '" << m_IPHreeqc.GetErrorString() << "' - ");
				UG_THROW("Error executing 'RunString(\"DUMP ...\")'!\n");
			}
			m_vUG4CellsDumpString[ci] = m_IPHreeqc.GetDumpString();
		}

		// Extract values of last cell (outflow values - only transported components)
		// from map m_mAllCompValues - can be printed by s1t_fprintf_outflow():
		extract_outflow_values(m_numCells, step, m_vUG4OutflowCompNames);

		UG_LOG(" done!\n");

		return 0;
	} // End of s1t_advection_step()
	
//private:
//protected:
};



}

#endif /* __PHREEQC_REACTION_H__ */
