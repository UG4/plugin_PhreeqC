/*
 * phreeqc_reaction.h
 *
 *  Created on: 20.11.2015
 *      Author: Ingo Heppner

Wofür ist diese Klasse? Was soll sie können?

Methoden:
init_phreeqc - called before time loop starts (ug3: phreeqc_main() (defined in RNT/rnt/pclib/phreeqc_main.c,  called by TSFV_PreProcess() (defined in RNT/rnt/pclib/rsysfv.c))
               this "coupling method" has to call especially the "open database" methode from the IPhreeqC lib.
call_phreeqc - called after every time step   (ug3: call_phreeqc() (defined in RNT/rnt/phreeqc/r3t_phreeqc.c, called by TSFV_PostProcess() (defined in RNT/rnt/pclib/rsysfv.c))
               this "coupling method" has to call especially the proper "solve" method from the IPhreeqC lib.

Attribute: Sowas wie
	argv[1] = "phreeqc.in";
	argv[2] = "phreeqc.out";
	argv[3] = "phreeqc.dat";

 */

#ifndef __PHREEQC_REACTION_H__
#define __PHREEQC_REACTION_H__

// New version with IPhreeqc  (../externals/phreeqcrm-3.3.2-10335/; 23102015ih):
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
class PhreeqCReaction  //: public ???<TAlgebra>
{

public:
	//	Algebra type
	typedef TAlgebra algebra_type;

	//	Vector type
	typedef typename TAlgebra::vector_type vector_type;

private:

//	communicator<int, double>* com;
	IPhreeqc iphreeqc;
	const char* m_database;
	const char* m_inputfile;
	const char* m_outputfile;

	// provides the step number we are in
	size_t stepNumber;

//protected:

public:

	PhreeqCReaction() {
	};

	virtual ~PhreeqCReaction() {
	};

	//	Name of this class
	virtual const char* name() const {return "PhreeqCReaction";}

	//	Set PhreeqC database
	void set_database(const char* file) {
		UG_LOG("PhreeqCReaction:set_database: Database    '" << file << "' chosen!\n");
		m_database = file;
	}

	//	Set PhreeqC input file
	void set_input(const char* file) {
		UG_LOG("PhreeqCReaction:set_input:    Input file  '" << file << "' chosen!\n");
		m_inputfile = file;
	}
	
	//	Set PhreeqC output file
	void set_output(const char* file) {
		UG_LOG("PhreeqCReaction:set_output:   Output file '" << file << "' chosen!\n");
		m_outputfile = file;
	}
	
////////////////////////////////////////////////////////////////////////////////
// init_phreeqc_candidate - this function will become a template for init_phreeqc and call_phreeqc!
////////////////////////////////////////////////////////////////////////////////

/**
 * This method transfers a grid function from ug4 to PhreeqC and vice versa on a vertex loop.
 * Thus, it can only be used if all degrees of freedom are located in the vertices only (e.g. P1
 * finite elements).
 *
 * @param[out] spGridFct			transferred grid function
 * @param[in] fct					symbolic name of function component
 * @param[in] ssGrp					subsets, where to transfer
 * @param[in] time					time point - needed?
 */
	template <typename TGridFunction>
	void init_phreeqc_candidate(SmartPtr<TGridFunction> spGridFct,
									const char* phreeqc_reactants_string, //  array of - transported - components
									const char* subsets,
									number time)
	{
                          
// get PhreeqC reactants
		std::vector<std::string> vPhreeqCReactants;
		std::string cmpString(phreeqc_reactants_string);
		TokenizeString(cmpString, vPhreeqCReactants, ',');
		if(vPhreeqCReactants.empty())
		{
			UG_THROW("# init_phreeqc_candidate: Huh - no PhreeqC reactants defined??");
			return;
		} else {
			UG_LOG("# init_phreeqc_candidate: Print values for reactants ");
			for(size_t cc = 0; cc < vPhreeqCReactants.size(); cc++)
				UG_LOG("'" << vPhreeqCReactants[cc] << "'\t");
			UG_LOG("\n");
		}

		size_t fct;
		bool bUseP1Interpolation = false;
		bool bAllowManyfoldInterpolation = false; // TODO: Get rid of these boolean variables
		for(size_t cc = 0; cc < vPhreeqCReactants.size(); cc++)
		{
// Copied from Interpolate():
//	get function id of name
			//std::string cmp(vPhreeqCReactants[cc]);
			const char *cmp = vPhreeqCReactants[cc].c_str();
			fct = spGridFct->fct_id_by_name(cmp);

//	check that function found
			UG_LOG("init_phreeqc_candidate: Check for component '" << cmp << "' ...");
			if(fct > spGridFct->num_fct())
				UG_THROW(" not found!? fct = '" << fct << "', spGridFct->num_fct()) = '" << spGridFct->num_fct() << "'\n");
			UG_LOG(" ok");
			
//	check if fast P1 interpolation can be used // TODO: Is checking this for one  every reactant enough??
		// \TODO: This should be improved. Manifold admissible if space continuous
			bUseP1Interpolation = false;
			if(spGridFct->local_finite_element_id(fct).type() == LFEID::LAGRANGE &&
			   spGridFct->local_finite_element_id(fct).order() == 1)
				bUseP1Interpolation = true;
			bAllowManyfoldInterpolation =
				(spGridFct->local_finite_element_id(fct).type() == LFEID::LAGRANGE);
		}
		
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

		for(size_t i = 0; i < ssGrp.size(); ++i)
		{
			//	get subset index
			const int si = ssGrp[i];

			//	skip if function is not defined in subset
//			if(!spGridFct->is_def_in_subset(fct, si)) continue;

			UG_LOG("# Subset index: " << si << "\n");
		
			// 	iterate over all elements (which are actually vertices here ...)
			iterEnd = spGridFct->template end<Vertex>(si);
			iter = spGridFct->template begin<Vertex>(si);
			for(; iter != iterEnd; ++iter)
			{
				//	get element
				Vertex* vrt = *iter;

				//	global position
				position_type glob_pos = aaPos[vrt];
				int dim = 2; // TODO: Set this value correctly!
				for(int ii = 0; ii < dim; ++ii)
					UG_LOG(glob_pos[ii] << "\t");
			
				//(*spInterpolFunction)(val, glob_pos, time, si);

				for(size_t cc = 0; cc < vPhreeqCReactants.size(); cc++)
				{
					const char *cmp = vPhreeqCReactants[cc].c_str();
					fct = spGridFct->fct_id_by_name(cmp);
					//	get multiindices of element
					spGridFct->dof_indices(vrt, fct, ind);

					//	print values at position
					number val;
					// 	loop all dofs
					for(size_t i = 0; i < ind.size(); ++i)
					{
						//	get value
						val = DoFRef(*spGridFct, ind[i]);
						UG_LOG(val << "\t");
					}
				}
				UG_LOG("\n");
			}
		}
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

	//	Proof of concept routine: Solve a stand-alone problem of PhreeqC
	int solve_example(void)
	{
  
		if (iphreeqc.LoadDatabase(m_database) != 0) {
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

	// A second proof of concept, using IPhreeqc::RunFile
	int solve_problem(void)
	{
  
		if (iphreeqc.LoadDatabase(m_database) != 0) {
			std::cout << iphreeqc.GetErrorString() << std::endl;
			return EXIT_FAILURE;
		}

		if (iphreeqc.RunFile(m_inputfile) != 0) {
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

//private:
//protected:
};



}

#endif /* __PHREEQC_REACTION_H__ */
