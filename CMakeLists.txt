# Copyright (c) 2011-2015:  G-CSC, Goethe University Frankfurt
# Author: Ingo Heppner
# Begin: 14.11.2015
# 
# This file is part of UG4.
# 
# UG4 is free software: you can redistribute it and/or modify it under the
# terms of the GNU Lesser General Public License version 3 (as published by the
# Free Software Foundation) with the following additional attribution
# requirements (according to LGPL/GPL v3 §7):
# 
# (1) The following notice must be displayed in the Appropriate Legal Notices
# of covered and combined works: "Based on UG4 (www.ug4.org/license)".
# 
# (2) The following notice must be displayed at a prominent place in the
# terminal output of covered works: "Based on UG4 (www.ug4.org/license)".
# 
# (3) The following bibliography is recommended for citation and must be
# preserved in all covered files:
# "Reiter, S., Vogel, A., Heppner, I., Rupp, M., and Wittum, G. A massively
#   parallel geometric multigrid solver on hierarchically distributed grids.
#   Computing and visualization in science 16, 4 (2013), 151-164"
# "Vogel, A., Reiter, S., Rupp, M., Nägel, A., and Wittum, G. UG4 -- a novel
#   flexible software system for simulating pde based models on high performance
#   computers. Computing and visualization in science 16, 4 (2013), 165-179"
# 
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Lesser General Public License for more details.

################################################################################
# PhreeqC plugin - this plugin provides an interface to PhreeqC, a C/C++ program
# for geochemical calculations (cf. http://wwwbrr.cr.usgs.gov/projects/GWC_coupled/phreeqc/).
#
# Currently the coupling is based on PhreeqC in the flavour 'IPhreeqc', cf. the
# article "Modules Based on the Geochemical Model PHREEQC for Use in Scripting
# and Programming Languages, available under ftp://brrftp.cr.usgs.gov/pub/charlton/iphreeqc/IPhreeqc.pdf
#
################################################################################
# 21022017:
# Testwise added inclusion of a library of PhreeqcRM (PhreeqcRM -- A reaction
# module for transport simulators based on the geochemical model PHREEQC.
# See http://wwwbrr.cr.usgs.gov/projects/GWC_coupled/phreeqc/index.html
# for the sources etc.
# Installation of that package is the same as for IPhreeqC.
# So far PhreeqCRM is not mandatory for running this plugin
################################################################################
 
# Specify the name of this plugin:
set(pluginName	PhreeqC)

# Specify the path to the plugin (relative to ug's root path) and its sources:
set(pluginPath  plugins/PhreeqC)
set(SOURCES	phreeqc_plugin.cpp s1t_phreeqc.h ug4_phreeqc.h)

# Specify the path to the IPhreeqC package (downloadable from e.g.
# ftp://brrftp.cr.usgs.gov/pub/charlton/iphreeqc/iphreeqc-3.3.2-10335.tar.gz):
# PhreeqcRM:
# ftp://brrftp.cr.usgs.gov/pub/charlton/phreeqcrm/phreeqcrm-3.3.10-12220.tar.gz

set( IPHREEQC_ROOT_PATH ${UG_ROOT_PATH}/${pluginPath}/externals/iphreeqc-3.3.5-10806)
set(PHREEQCRM_ROOT_PATH ${UG_ROOT_PATH}/${pluginPath}/externals/phreeqcrm-3.3.10-12220)

################################################################################
# TODO:
# Make these PhreeqC packaged installable by 'uginstall', and make path to
# PhreeqC configurable via CMake parameter - detect path to the PhreeqC-Library:
#
#if(PHREEQC_PATH)
#    # the user can supply a PHREEQC path for his own compiled PhreeqC library   
#    set(INTERNAL_PHREEQC_PATH "${PHREEQC_PATH}")
#    message(STATUS "Info: PHREEQC is ON, using user provided path ${INTERNAL_PHREEQC_PATH}")
#else(PHREEQC_PATH)
#    UGInstall("PHREEQC" INTERNAL_PHREEQC_PATH)
#    message(STATUS "Info: PHREEQC is ON, using uginstall provided path ${INTERNAL_PHREEQC_PATH}")    
#endif(PHREEQC_PATH)
################################################################################

message(STATUS "    ###### Begin of CMakeLists.txt for PhreeqC plugin: ################################################")
message(STATUS "    INFO:          'UG_ROOT_PATH'  = '${UG_ROOT_PATH}'      (TMP)")
message(STATUS "    INFO:    'IPHREEQC_ROOT_PATH'  = '${IPHREEQC_ROOT_PATH}' (TMP)")
message(STATUS "    INFO:   'PHREEQCRM_ROOT_PATH'  = '${PHREEQCRM_ROOT_PATH}' (TMP)")

if(DEBUG)
	set( IPHREEQC_LIB_BASENAME  IPhreeqcd) # base name of IPhreeqc lib if built with CMAKE_BUILD_TYPE = 'Debug'
	set(PHREEQCRM_LIB_BASENAME PhreeqcRMd) # base name of PhreeqcRM lib if built with CMAKE_BUILD_TYPE = 'Debug'
else(DEBUG)
	set( IPHREEQC_LIB_BASENAME  IPhreeqc)  # base name of IPhreeqc lib if built with CMAKE_BUILD_TYPE = ''
	set(PHREEQCRM_LIB_BASENAME PhreeqcRM)  # base name of PhreeqcRM lib if built with CMAKE_BUILD_TYPE = 'Debug'
endif(DEBUG)
message(STATUS "    INFO: 'IPHREEQC_LIB_BASENAME'  = '${IPHREEQC_LIB_BASENAME}' - TMP)")
message(STATUS "    INFO: 'PHREEQCRM_LIB_BASENAME' = '${PHREEQCRM_LIB_BASENAME}' - TMP)")

#MESSAGE(STATUS "    INFO: CMAKE_FIND_LIBRARY_SUFFIXES before resetting: " ${CMAKE_FIND_LIBRARY_SUFFIXES} )
if (STATIC_BUILD)
	# Force 'find_library()' to find the static version of the IPhreeqC library (cf.
	# http://stackoverflow.com/questions/16344302/cmake-ignores-static-library-link-request;
	# for the Windows related settings cf.
	# http://stackoverflow.com/questions/3762057/cmake-how-to-produce-binaries-as-static-as-possible.
	# NOTE: After switching to or from '-DSTATIC_BUILD=ON' you might have to delete your CMakeCache.txt):
	IF(WIN32)
		SET(CMAKE_FIND_LIBRARY_SUFFIXES .lib .a ${CMAKE_FIND_LIBRARY_SUFFIXES})
	ELSE(WIN32)
		SET(CMAKE_FIND_LIBRARY_SUFFIXES .a ${CMAKE_FIND_LIBRARY_SUFFIXES})
	ENDIF(WIN32)
endif(STATIC_BUILD)
#MESSAGE(STATUS "    INFO: CMAKE_FIND_LIBRARY_SUFFIXES after  resetting: " ${CMAKE_FIND_LIBRARY_SUFFIXES} )
	
################################################################################
# Find library for IPhreeqC:
find_library(IPHREEQC_LIB NAMES ${IPHREEQC_LIB_BASENAME} PATHS ${IPHREEQC_ROOT_PATH}/build/)

if(${IPHREEQC_LIB} STREQUAL "IPHREEQC_LIB-NOTFOUND")
	message(FATAL_ERROR "    ERROR in PhreeqC CMakeLists.txt: Couldn't find an IPhreeqC library in the specified path.")
else(${IPHREEQC_LIB} STREQUAL "IPHREEQC_LIB-NOTFOUND")
	message(STATUS "    INFO: 'IPHREEQC_LIB'  found at : '${IPHREEQC_LIB}'       (by 'find_library()')")
endif(${IPHREEQC_LIB} STREQUAL "IPHREEQC_LIB-NOTFOUND")

# ================================================================================
# Find library for PhreeqcRM:
find_library(PHREEQCRM_LIB NAMES ${PHREEQCRM_LIB_BASENAME} PATHS ${PHREEQCRM_ROOT_PATH}/build/)

if(${PHREEQCRM_LIB} STREQUAL "PHREEQCRM_LIB-NOTFOUND")
	message(WARNING "    WARNING in PhreeqC CMakeLists.txt: Couldn't find an PhreeqcRM library in the specified path.") # currently only a warning.
else(${PHREEQCRM_LIB} STREQUAL "PHREEQCRM_LIB-NOTFOUND")
	message(STATUS "    INFO: 'PHREEQCRM_LIB' found at : '${PHREEQCRM_LIB}'       (by 'find_library()')")
endif(${PHREEQCRM_LIB} STREQUAL "PHREEQCRM_LIB-NOTFOUND")

message(STATUS "    ###### End   of CMakeLists.txt for PhreeqC plugin: ################################################")

################################################################################
# The code below doesn't have to be changed (usually)
################################################################################
cmake_minimum_required(VERSION 2.6)

project(UG_PLUGIN_${pluginName})

# include the definitions and dependencies for ug-plugins.
include(${UG_ROOT_CMAKE_PATH}/ug_plugin_includes.cmake)

if(buildEmbeddedPlugins)
	message(STATUS "    INFO: 'buildEmbeddedPlugins' is true (TMP)")
	# add the sources to ug4's sources
	ExportSources(${CMAKE_CURRENT_SOURCE_DIR} ${SOURCES})
	ExportDependencies(${IPHREEQC_LIB})
	if(NOT ${PHREEQCRM_LIB} STREQUAL "PHREEQCRM_LIB-NOTFOUND")
	       ExportDependencies(${PHREEQCRM_LIB})
	endif(NOT ${PHREEQCRM_LIB} STREQUAL "PHREEQCRM_LIB-NOTFOUND")
	ExportIncludes(${IPHREEQC_ROOT_PATH}/src
		       ${IPHREEQC_ROOT_PATH}/src/phreeqcpp/common
		       ${IPHREEQC_ROOT_PATH}/src/phreeqcpp/PhreeqcKeywords
		       # include pathes for PhreeqcRM (should not harm if not existent)
		       ${PHREEQCRM_ROOT_PATH}/src #                                  # for PhreeqcRM.h ("main" header file of PhreeqcRM lib)
		       ${PHREEQCRM_ROOT_PATH}/src/IPhreeqcPhast/IPhreeqc/phreeqcpp/) # for NameDouble.h (and maybe further header files inside that path (NameDouble.h was the first not found))
else(buildEmbeddedPlugins)
#	message(STATUS "    INFO: 'buildEmbeddedPlugins' is false (TMP)")
	# create a shared library from the sources and link it against ug4.
	add_library(${pluginName} SHARED ${SOURCES})

#	get_property(inc_dirs DIRECTORY PROPERTY INCLUDE_DIRECTORIES)
#	message(STATUS "    INFO: Before executing 'include_directories()': 'INCLUDE_DIRECTORIES' = '${inc_dirs}'; TMP)")
	include_directories(${IPHREEQC_ROOT_PATH}/src
		            ${IPHREEQC_ROOT_PATH}/src/phreeqcpp/common
			    ${IPHREEQC_ROOT_PATH}/src/phreeqcpp/PhreeqcKeywords)
#	get_property(inc_dirs DIRECTORY PROPERTY INCLUDE_DIRECTORIES)
#	message(STATUS "    INFO: After  executing 'include_directories()': 'INCLUDE_DIRECTORIES' = '${inc_dirs}'; TMP)")

#	message(STATUS "    INFO: Before setting   'linkLibraries': 'linkLibraries' = '${linkLibraries}' (TMP)")
	set(linkLibraries ${linkLibraries} ${IPHREEQC_LIB})
#	message(STATUS "    INFO: After  setting   'linkLibraries': 'linkLibraries' = '${linkLibraries}' (TMP)")

	target_link_libraries (${pluginName} ug4)
	target_link_libraries (${pluginName} ${IPHREEQC_LIB})
endif(buildEmbeddedPlugins)
