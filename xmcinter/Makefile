#-------------------------------------------------------
# MAKE FILE FOR XMCINTER
# ------------------------------------------------------

MYHOME=/afs/physto.se/home/k/kanderss/
CFIO_INC_DIR=${MYHOME}/packages/cfitsio/include/
#CFIODIR=${MYHOME}/packages/cfitsio/lib/
PLPLOT_INC_DIR=${MYHOME}/packages/plplot/include/
#PLPLOTDIR=${MYHOME}/packages/plplot/lib/
GSL_INC_DIR=${MYHOME}/packages/gsl/include/
#GSLDIR=${MYHOME}/packages/gsl/lib/

LIBDIR=${MYHOME}/packages/lib/
CC=gcc
INC=		-I${CFIO_INC_DIR} -I${PLPLOT_INC_DIR} -I${GSL_INC_DIR}

#LDFLAGS=        -L${CFIODIR} -lcfitsio -L${PLPLOTDIR} -lplplotd -L${GSLDIR} -lgsl -lgslcblas
LDFLAGS=        -L${LIBDIR} -lcfitsio -lplplotd -lgsl -lgslcblas

xmcinter:	xmcinter.o xmcistat.o xmci3d.o
		${CC} -o $@  xmcinter.o xmcistat.o xmci3d.o ${LDFLAGS} 

xmcinter.o:	xmcinter.c xmcinter.h xmcistat.h xmci3d.h
		${COMPILE.c} ${INC} -o xmcinter.o xmcinter.c 

xmcistat.o:	xmcistat.c xmcinter.h xmcistat.h xmci3d.h
		${COMPILE.c} ${INC} -o xmcistat.o xmcistat.c 

xmci3d.o:	xmci3d.c xmcinter.h xmcistat.h xmci3d.h
		${COMPILE.c} ${INC} -o xmci3d.o xmci3d.c 

