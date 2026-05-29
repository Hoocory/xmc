# XMC
                              
* XMC Author:	John Peterson 
* XMC Editors:	Karl Andersson, Phil Marshall, En-Hsin Peng, Kari Frank

Description: 
Forward folding X-ray data analysis code, including accurate and efficient Monte Carlo simulation of XMM and Chandra instruments and many-parameter emisson modelling with MCMC exploration .

# Installation Instructions
git repository maintained by Kari Frank

## 1) Get source code and dependencies

### a) Using git to get xmc

Clone repository from github:

`git clone https://kariannfrank@github.com/kariannfrank/xmc.git`

This will create a directory in the current working directory called "xmc".

### b) Get calibration files

You will also need some database files.  These files are too large for git; you can
get the tar file instead by downloading it from https://drive.google.com/open?id=0B6GmUv5_7-TWSjdzWEItMWdkX1E or 
requesting it from Kari Frank at franka01@gmail.com.  Simply unzip the file in a 
sensible location; it will create a new xmc_data/ directory.  Note that this directory
has been updated to include all the files necessary for using non-equilibrium models 
(copied from heasoft).

For a clean local checkout, put these files in `xmc_calb/` at the repository root
instead.  The configure script now prefers that layout:

```
xmc/
  external/
    heasoft-6.15.1/
      <arch>/
        headas-init.csh
  xmc_calb/
    rgs1_response.fit
    rgs2_response.fit
    spectral/xspec/manager/
    data/
```

`xmc_calb/` is ignored by git, apart from its placeholder file.

### c) Install HEASoft 6.36

Get the heasoft-6.36.0 source code from https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/download.html.

Note that this is not the same source code you might find elsewhere for heasoft-6.15.1;
this tar file already has the xspec nei apec data with the Borkowski updates (for 
neivers 2.0), and has had a few of the xspec functions slightly  modified to use
neivers 2.0 by default.  It is still necessary to manually copy the NEI model data files
into the spectra/modelData directory after compiling.

Short version of heasoft installation instructions:
```
tar -xzf heasoft-6.36.tar
cd heasoft-6.36/BUILD_DIR 
./configure
make
make install
```

### d) Install Chandra marx code
You might be able to skip this step if you are not going to use any Chandra data.
```
cd marx_4.0-dist
./configure
make
cd ../

## 2) Compiling xmc

In the home xmc directory
`cd xmc/`
```

Run the configure script

```
./configure
./makeall
```
Note: If using a pre-made setup file (e.g. from a previous identical installation) than can skip the configure step. However, in this case you must manually create empty bin/ and lib/ directories.

The configure script writes the data locations into `setup`: `XMCDATADIR` and
`RESPONSE_DIR` point to `xmc_calb/`, `XMCDATADIR2` points to `xmc_calb/data/`,
and `XSPEC_MDATA_DIR` points to `xmc_calb/spectral/xspec/manager/`.  It also
looks under `external/` for an installed HEASoft directory before prompting.

The scripts "xmc" is the executable script - you may want to link this to your
bin directory:

```
tcsh
source setup
./xmc
```

Alternatively, since it is usually necessary to source the 
setup file and set the LD_LIBRARY_PATH, you may want to create 
a script such as start_xmc.csh (included in the xmc repository), 
and create an alias for it in your .cshrc file.
