# PhreeqC #

**PhreeqC** is a **UG4-Plugin** that provides an interface to PhreeqC, a C/C++
program for geochemical calculations (cf. http://wwwbrr.cr.usgs.gov/projects/GWC_coupled/phreeqc/).

Copyright 2011-2016 Goethe Center for Scientific Computing, University Frankfurt

## Installation
Install into $UG4_ROOT/plugins. PhreeqC is included as a submodule. Please add as follows
```
git submodule init
git submodule update
```
Then activate plugin in UG4.
```
cmake -DPhreeqC=ON ..
make
```

Please install/clone this repository through UG4's package manager
[ughub](https://github.com/UG4/ughub).
