################################################################################
Begin: 13.11.2015
Author: Ingo Heppner, Ingo.Heppner@gcsc.uni-frankfurt.de

PhreeqC plugin - this plugin provides an interface to PhreeqC, a C/C++ program
for geochemical calculations. General and detailed information can be found
at http://wwwbrr.cr.usgs.gov/projects/GWC_coupled/phreeqc/.

Currently the coupling is based on PhreeqC in the flavour 'IPhreeqc', cf. the
article "Modules Based on the Geochemical Model PHREEQC for Use in Scripting
and Programming Languages, available from
ftp://brrftp.cr.usgs.gov/pub/charlton/iphreeqc/IPhreeqc.pdf


General remark:
IPhreeqC is delivered with a CMakeLists.txt file for building IPhreeqC under
Windows. It turned out that it can, with a few modification, be used under
MacOS X too.

Currently building IPhreeqC is tested under Mac OS X 10.9.5 only so far, using
CMake 3.3.2 (the command line tool is installed via MacPorts; a GUI version of
CMake (CMake.app) is available from
http://www.cmake.org/files/dev/cmake-3.3.20150715-g64d13-Darwin-universal.dmg).

################################################################################
Prerequisites:
ug4 and (in particular) plugin PhreeqC is installed, environment variable
$UG4_ROOT, containing the path to ug4's top level directory, is defined.

Essentially (with packages on github and on quadruped available; for the latter do
'ughub addsource quadruped gitolite@quadruped.gcsc.uni-frankfurt.de:ug4-packages'):

1. Clone ug4 by doing e.g.
cd $HOME
mkdir ug4
cd ug4
ughub init
2. Install the following packages:
ughub install ConvectionDiffusion
ughub install conv_diff_app
ughub install d3f_app
ughub install PhreeqC
(Further packages are installed too, if required by those packages.)


0. Download of IPhreeqC (adapt version and revision number accordingly):
================================================================================

Platforms:
* Linux and Mac OS X:
  ftp://brrftp.cr.usgs.gov/pub/charlton/iphreeqc/iphreeqc-3.3.5-10806.tar.gz

* Windows:
  ftp://brrftp.cr.usgs.gov/pub/charlton/iphreeqc/iphreeqc-3.3.5-10806.zip


Documentation:
ftp://brrftp.cr.usgs.gov/pub/charlton/iphreeqc/README.IPhreeqc.10335.TXT


Installation of IPhreeqC:
Unzip and unpack the TAR ball into (or move the already unpacked folder to)
directory '$UG4_ROOT/plugins/PhreeqC/externals/'.

Result: Now a folder
$UG4_ROOT/plugins/PhreeqC/externals/iphreeqc-3.3.5-10806/
exists.

Remark:
Maybe there is a better place for that stuff, but this is the place where CMake
currently looks for the IPhreeqC library when configuring the build process of
ug4!

################################################################################
Configuring IPhreeqC:
################################################################################
The build process of IPhreeqC is configured by CMake, controlled by a file
'CMakeLists.txt' contained in IPhreeqC's top level directory. The following
modifications appeared to be necessary for Mac OS X - feel free to add
modificatons according to the needs of your system:

1. Add the following blocks to IPhreeqC's CMakeLists.txt (contained in its
top level directory):
================================================================================

1.1 Just before the line '# overide docdir on windows':

# 1. To get rid of "CMake Warning (dev):  Policy CMP0042 is not set ..." on Mac OS X:
if(APPLE AND BUILD_SHARED_LIBS)
  set(CMAKE_MACOSX_RPATH ON)
endif()

1.2 Just before the block 'SET(IPhreeqc_Headers ...)':

# 2. To get rid of "illegal character encoding in string literal" warnings
# (which is due to limitations of clang compared to "real" gcc, cf.
# http://stackoverflow.com/questions/23666809/clang-encoding-warning),
# e.g. "... print.cpp:1470:67: warning: illegal character encoding in string
# literal [-Winvalid-source-encoding]"):
if ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "Clang")
  target_compile_definitions(IPhreeqc PUBLIC NO_UTF8_ENCODING)
endif ()

TODO: Is there a cure for the warnings one gets between 90% and 91% of compilation?
I.e.
"clang: warning: treating 'c' input as 'c++' when in C++ mode, this behavior is deprecated"
and
"/Applications/Xcode.app/Contents/Developer/Toolchains/XcodeDefault.xctoolchain/usr/bin/ranlib: \
                                 file: libIPhreeqcd.a(ChartHandler.cpp.o) has no symbols"

RESULT:
A copy of the so modified 'CMakeLists.txt' is provided in $UG4_ROOT/plugins/PhreeqC/externals/:
File 'CMakeLists_iphreeqc-3.3.5.txt'.

Copy it from there into your copy of IPhreeqC as 'CMakeLists.txt' (i.e. without
version number):

cd $UG4_ROOT/plugins/PhreeqC/externals/
cp CMakeLists_iphreeqc-3.3.5.txt iphreeqc-3.3.5-10806/CMakeLists.txt

NOTE:
If you have installed another version of IphreeqC best is to *merge*
file 'CMakeLists_iphreeqc-3.3.5.txt' into the *existing* 'CMakeLists.txt' of
that package (using a diff tool, e.g. ediff in emacs)!


2. Create a build directory in the top level directory of IPhreeqC, eg. 'build/':
================================================================================
cd $UG4_ROOT/plugins/PhreeqC/externals/iphreeqc-3.3.5-10806/
mkdir build

3. Actually configure IPhreeqC (here: Debug build of a static library ('*.a'):
================================================================================
cd build/
cmake -DBUILD_SHARED_LIBS:BOOL="0" -DCMAKE_BUILD_TYPE:STRING="Debug" ..

################################################################################
Building IPhreeqC:
################################################################################
Execute 'make' in the build directory

make

Result with the above settings: A library has been build:

$UG4_ROOT/plugins/PhreeqC/externals/iphreeqc-3.3.5-10806/build/libIPhreeqcd.a


To build a shared library instead (also with debug info) simply execute:
cmake -DBUILD_SHARED_LIBS:BOOL="1" -DCMAKE_BUILD_TYPE:STRING="Debug" ..
make

################################################################################
Building ug4 with PhreeqC plugin
################################################################################
1. Edit $UG4_ROOT/plugins/PhreeqC/CMakeLists.txt to point to your IPhreeqC
version. I.e. set the CMake variable 'PHREEQC_ROOT_PATH' appropriately.

For the IPhreeqC version from above (line 53 of above CMakeLists.txt):
set(PHREEQC_ROOT_PATH ${UG_ROOT_PATH}/${pluginPath}/externals/iphreeqc-3.3.5-10806)

2. Go to your ug4 build directory and execute CMake with at least parameter
'-DPhreeqC=ON' to enable the PhreeqC plugin, e.g.:

cd $UG4_ROOT
mkdir build # (if not already existing)
cd build

# Cmake options as of 06012016:
cmake -DDIM="2" -DCPU=1 \
      -DDEBUG=ON -DDEBUG_LOGS=ON \
      -DSTATIC_BUILD=ON \
      -DSuperLU=ON \
      -DConvectionDiffusion=ON -Dd3f=ON -DPhreeqC=ON ..

3. Then execute make, e.g.

make -j2

################################################################################
4. Go to ug4's bin directory and run ugshell with a PhreeqC script, e.g:
################################################################################

cd ../bin/
ugshell -ex ../apps/d3f_app/phreeqc/test_phreeqc_plugin.lua -logtofile test_phreeqc_plugin_example11_nCells40.log 


################################################################################
5. Visualization of results
################################################################################

5.1 Gnuplot:
See "Usage" in the Gnuplot control files provided for details. Essentially:
Just execute Gnuplot with a control file in a unix shell e.g.:

   gnuplot ug4s1t_ex11.gnu

5.2 ParaView:
Activate VTK output in the LUA script controlling your simulation.
To render results of e.g. a time series generated by a simulation run
execute in a unix shell (assuming that 'paraview' points somehow to the
ParaView executable):

paraview --data=thorium_chain.pvd

For Bash on Mac OS X this can be accomplished e.g. by defining an alias to the
ParaView executable:

alias paraview='/Applications/paraview.app/Contents/MacOS/paraview'


For a 3-D representation add e.g. the filter "Warp By Scalar" (in ParaView
menu "Filters > Search...", search for "Warp"); adapt scaling factor if nec.
