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

Currently building IPhreeqC is only tested under Mac OS X 10.9.5 only so far,
using CMake 3.3.2 (command line version installed via MacPorts; GUI version
(CMake.app) downloaded from
http://www.cmake.org/files/dev/cmake-3.3.20150715-g64d13-Darwin-universal.dmg).

################################################################################
0. Download of IPhreeqC (adapt version and revision number accordingly):
################################################################################

ftp://brrftp.cr.usgs.gov/pub/charlton/iphreeqc/iphreeqc-3.3.2-10335.tar.gz

Documentation:
ftp://brrftp.cr.usgs.gov/pub/charlton/iphreeqc/README.IPhreeqc.10335.TXT

Installation of IPhreeqC:
Unzip and unpack the TAR ball into (or move the folder to) directory
'plugins/PhreeqC/externals/' (just below your ug4 main directory, i.e. $UG4_ROOT)

Remark: Maybe there is a better place for such stuff, but this is the place where
currently CMake looks for IPhreeqC library when configuring the build process of
ug4!

################################################################################
1. Configuring IPhreeqC:
################################################################################

1.1 Add the following two blocks to IPhreeqC's CMakeLists.txt (top level directory):

# 1. Added to get rid of "CMake Warning (dev):  Policy CMP0042 is not set ..." when generating:
if(APPLE)
  set(CMAKE_MACOSX_RPATH ON)
endif()

# 2. Added to get rid of "illegal character encoding in string literal" warnings
# (which is due to limitations of clang compared to "real" gcc,
# cf. http://stackoverflow.com/questions/23666809/clang-encoding-warning), e.g.
# "... print.cpp:1470:67: warning: illegal character encoding in string literal [-Winvalid-source-encoding]"):
if ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "Clang")
  target_compile_definitions(IPhreeqc PUBLIC NO_UTF8_ENCODING)
endif ()


1.2 Create a build directory, e.g.

mkdir build

Complete path of this directory according to these instructions:
$UG4_ROOT/plugins/PhreeqC/externals/iphreeqc-3.3.2-10335/build


1.3 Run CMake from command line, e.g for a static debug build:
cmake -DBUILD_SHARED_LIBS:BOOL="0" -DCMAKE_BUILD_TYPE:STRING="Debug" ..

################################################################################
2. Build IPhreeqC library:
################################################################################

Then execute

make

Result with the above settings: A library has been build:

$UG4_ROOT/plugins/PhreeqC/externals/iphreeqc-3.3.2-10335/build/libIPhreeqcd.a


To build a shared library instead (also with debug info) simply execute:
cmake -DBUILD_SHARED_LIBS:BOOL="1" -DCMAKE_BUILD_TYPE:STRING="Debug" ..
make

################################################################################
3. Build PhreeqC plugin that links in the PhreeqC library:
################################################################################

Go to your ug4 build directory and execute CMake with parameter '-DPhreeqC=ON' to
enable the PhreeqC plugin, e.g.:

cmake -DDIM="1;2" -DCPU=1 \
      -DDEBUG=ON -DDEBUG_LOGS=ON \
      -DSTATIC_BUILD=ON \
      -DConvectionDiffusion=ON -DPhreeqC=ON ..

Then execute

make

################################################################################
4. Go to ug4's bin directory and run ugshell with a PhreeqC script, e.g:
################################################################################

cd ../bin/
ugshell -ex ../apps/conv_diff/phreeqc_ex11.lua -logtofile phreeqc_ex11.log -verb

TODO: Provide this script!
