********************************************************************************

		XMC
                              
Author:	John Peterson 
Editors:	Karl Andersson, Phil Marshall

Description: 
		Forward folding X-ray data analysis	code,
		including accurate and efficient Monte Carlo simulation of XMM and 
		Chandra instruments and  many-parameter emisson modelling with 
		MCMC exploration   

History: 
      	May 2004	Version 1.0 submitted to cvs
            
            
********************************************************************************

1) Using CVS
^^^^^^^^^^^^

Read cvs.txt in this directory for details on how cvs works - as a user one only
needs the following command to check out the xmc source code:

cvs -d /afs/slac/g/ki/ki01/cvs co xmc

This will create a subdirectory in the current working directory called "xmc". 
cd to this directory.

cd xmc

You will also need some database files - these are in 

/nfs/slac/g/ki/ki01/jrpeters/xmc_data

It is not necessary for you to have your own copy - just the configure script
needs to be told where to tell xmc to look. I recommend making a soft link:

ln -s /nfs/slac/g/ki/ki01/jrpeters/xmc_data .


* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * 

2) Compiling the code
^^^^^^^^^^^^^^^^^^^^^

First do the Chandra analysis code, marx:

cd marx_4.0-dist
./configure
make

Now the xmc code itself:

./configure

You may be promted for a path to the pgplot and fitsio libraries and include
files - at SLAC this is where they live:

cfitsio:
                                                                                
/afs/slac.stanford.edu/g/ki/ki01/lib
/afs/slac.stanford.edu/g/ki/ki01/include
                                                                                
pgplot:
                                                                                
/afs/slac.stanford.edu/g/ki/ki01/pgplot


Now do 

./makeall

to compile the code.

The scripts "xmc" is the exectuable script - you should link this to your
bin directory:

source setup
cd ~/bin
ln -s $XMCDIR/xmc .
cd -

********************************************************************************
