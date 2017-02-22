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

Currently building IPhreeqC is tested under Mac OS X 10.9.5 and Linux so far.
Under Mac OSX CMake 3.3.2 as a command line tool was used (installed via
MacPorts).
A GUI version of CMake (CMake.app under Mac OS X) is available from
http://www.cmake.org/files/dev/cmake-3.3.20150715-g64d13-Darwin-universal.dmg).

################################################################################
Prerequisites:
ug4 and (in particular) plugin PhreeqC is installed, environment variable
$UG4_ROOT, containing the path to ug4's top level directory, is defined.

Essentially (starting "from scratch"; with 'ughub' installed and packages on
github and on quadruped available to you):

1. Clone ug4 by doing e.g.
cd $HOME
mkdir ug4
cd ug4

ughub init
ughub addsource quadruped gitolite@quadruped.gcsc.uni-frankfurt.de:ug4-packages


2. Install the following packages:
ughub install d3f_app
ughub install PhreeqC

Further packages required by these packages are installed automatically
(especially 'ugcore' and the 'd3f' plugin).
'd3f_app' also contains LUA scripts for working with the PhreeqC plugin.

Result:
ls plugins/
ConvectionDiffusion  d3f  LevelSet  PhreeqC  SuperLU

ls apps/
d3f_app


3. Download IPhreeqC into plugin folder, sub folder externals/:

$UG4_ROOT/plugins/PhreeqC/externals/

Then build IPhreeqC, and then ug4, see next steps!

################################################################################
Download of IPhreeqC (adapt version and revision number accordingly):
################################################################################

Short documentation:
ftp://brrftp.cr.usgs.gov/pub/charlton/iphreeqc/README.IPhreeqc.10335.TXT

Platforms:
* Linux and Mac OS X:
  ftp://brrftp.cr.usgs.gov/pub/charlton/iphreeqc/iphreeqc-3.3.5-10806.tar.gz

* Windows:
  ftp://brrftp.cr.usgs.gov/pub/charlton/iphreeqc/iphreeqc-3.3.5-10806.zip

After downloading (via e.g. 'wget ftp://brrftp...') unzip / unpack the TAR ball /
zip file into (or move the already unpacked folder to) directory
'$UG4_ROOT/plugins/PhreeqC/externals/'.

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
'CMakeLists.txt' contained in IPhreeqC's top level directory.

It turned out that it can be used without modification to compile IPhreeqC on
Linux, and should so also for windows.


For Mac OS X the following modifications appeared to be necessary - if nec.
add modifications according to the needs of your system (and please let us know
about these modifications):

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
file 'CMakeLists_iphreeqc-3.3.5.txt' with the 'CMakeLists.txt' delivered with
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
1. Check $UG4_ROOT/plugins/PhreeqC/CMakeLists.txt that the CMake variable
'PHREEQC_ROOT_PATH' points to your IPhreeqC version.

For the IPhreeqC version used in this docu it is set in line 53:
set(PHREEQC_ROOT_PATH ${UG_ROOT_PATH}/${pluginPath}/externals/iphreeqc-3.3.5-10806)

Modify this line if needed.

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

Options for a non-static build:
cmake -DDIM="2" -DCPU=1 \
      -DDEBUG=ON -DDEBUG_LOGS=ON \
      -DSTATIC_BUILD=OFF \
      -DSuperLU=ON \
      -DConvectionDiffusion=ON -Dd3f=ON -DPhreeqC=ON ..



3. Then execute make, e.g.

make -j2

################################################################################
4. Go to ug4's bin directory and run ugshell with a PhreeqC script, e.g:
################################################################################

cd ../bin/
ugshell -ex ../apps/d3f_app/phreeqc/test_phreeqc_plugin.lua -logtofile test.log

or
ugshell -ex ../apps/d3f_app/phreeqc/ug4s1t_phreeqc.lua -logtofile ug4s1t_phreeqc_ex11.log

or
ugshell -ex ../apps/d3f_app/phreeqc/ug4_phreeqc.lua -logtofile ug4_phreeqc_ex11.log

################################################################################
5. Visualization of results
################################################################################

5.1 Gnuplot:
Gnuplot control files that allow to easily graphically display results of a
simulation run are provided together with some of the above LUA scripts in
../apps/d3f_app/phreeqc/. Copy them to your $UG4_ROOT/bin, or maybe better:
create symlinks in your $UG4_ROOT/bin/ folder:

cd $UG4_ROOT/bin/
ln -s ../apps/d3f_app/phreeqc/ug4s1t_phreeqc_ex11.gnu ug4s1t_phreeqc_ex11.gnu
ln -s ../apps/d3f_app/phreeqc/ug4_phreeqc_ex11.gnu    ug4_phreeqc_ex11.gnu

To plot results just execute Gnuplot with a control file in a unix shell, e.g.
(you might adapt the Gnuplot terminal according to your needs (i.e. modify the
command 'set terminal xyz' at the beginning of the file)):

gnuplot ug4s1t_phreeqc_ex11.gnu

See the "Usage" section at the beginning of these Gnuplot control file for
some details.


5.2 ParaView:
Activate VTK output in the LUA script controlling your simulation. To render
results of a time series generated by a simulation run execute in a unix shell,
e.g.:

paraview --data=ug4_phreeqc_ex11.pvd

This starts ParaView and loads the data files described by the pvd file (assuming
that 'paraview' points somehow to the ParaView executable; for the Bash shell and
ParaView on Mac OS X this can be accomplished e.g. by defining an alias to the
ParaView executable:
alias paraview='/Applications/paraview.app/Contents/MacOS/paraview')


Further options in ParaView:
After loading the data for a 3-D representation of a 2-D problem add e.g. the
filter "Warp By Scalar" (menu "Filters > Search...", search for "Warp"; then
adapt scaling factor if necessary).

################################################################################
6. Coupling PhreeqcRM to ug4
################################################################################
Testwise support for coupling PhreeqcRM (PhreeqcRM -- A reaction module for transport
simulators based on the geochemical model PHREEQC) to ug4 via PhreeqC plugin added.

To use it: Install a PhreeqcRM library by
* downloading PhreeqcRM from http://wwwbrr.cr.usgs.gov/projects/GWC_coupled/phreeqc/index.html
* build a library (corresponding steps as for building a IPhreeqC library, see above).

To activate its functionality define the macro '#define _USE_PHREEQCRM_' at the
beginning of ug4_phreeqc.h.

Currently a PhreeqcRM library is only mandatory if that macro is defined.
