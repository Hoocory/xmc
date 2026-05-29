#! /bin/csh -f

source $local/xmc/setup
setenv LD_LIBRARY_PATH $HEADAS/lib

if ( $#argv == 0) then
    $XMCDIR/xmc
else
    $XMCDIR/xmc < $1 >& xmc.out
endif

exit
