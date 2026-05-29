#-------------------------------------------------------
# MAKE FILE FOR mkdetmap.c 
# ------------------------------------------------------

CIAODIR= /home/epeng/PROGRAM/ciao-4.2
CC= gcc -Wall -fPIC
FC= g++

LDFLAGS=  -L${CIAODIR}/ots/lib -lcfitsio -lreadline -lhistory -lncurses -lwcs\
-O3 -L${CIAODIR}/lib -lcxcparam -lpix -lcaldb4 -lmatrix -lascdm -lregion -lNewHdr2 -lds -lstk -lerr -lm -L/lib -ldl

INC= -I${CIAODIR}/include -I${CIAODIR}/src/include -I${CIAODIR}/src/lib/cxcparam/main -I${CIAODIR}/ots/include \
       -DHDR_LIB_V2 -DUSING_CALDB4 -DIRAFHOST -O3


mkdetmap:	mkdetmap.o 
	${FC} $(LFLAGS) -o $@ mkdetmap.o \
        $(LDFLAGS) 

mkdetmap.o:  mkdetmap.c 
	$(COMPILE.c) ${INC} -o $@ mkdetmap.c

