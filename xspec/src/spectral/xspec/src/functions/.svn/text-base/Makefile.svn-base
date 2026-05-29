#-------------------------------------------------------------------------------
# Begin general LHEA macros
#-------------------------------------------------------------------------------
# Identity of this directory; used by hmake to set LHEA_SRC
# It is essential that this macro be correctly set, even though
# it is not explicitly used in the Makefile:
LHEA_ID		=	spectral/xspec/src/functions

# Directories in which built items are placed during the build process
BLDINC		=	${LHEA_SRC}/include
BLDLIB		=	${LHEA_SRC}/lib.tmp

# Name of package
PKG		=	spectral/xspec

# Top directory of this package tree
PKGTOP		=	${LHEA_SRC}/${PKG}

# Force Bourne shell to be used for commands
SHELL		=	/bin/sh
#-------------------------------------------------------------------------------
# End general LHEA macros
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# Begin compilation-related macros
#-------------------------------------------------------------------------------
# C source files
CSRC		=	gisres.c gisresf.c xsudmget.c

# Fortran source files
FSRC		=	ascxrt.f atdata.f bb.f bbm.f c6mekl.f c6pmekl.f \
			c6pvmkl.f c6vmekl.f cemekl.f cevmkl.f clcmek.f \
			cluster.f compbb.f compls.f compst.f cont.f disk.f \
			diskm.f disko.f ea.f erebin.f fbg.f fespecs.f fgunc.f \
			fmekal.f fninit.f fpunc.f gaunt.f gphoto.f grad.f \
			inibin.f kummr.f ldaped.f ldpfil.f make_psf.f meksub.f \
			pflbol.f pfltmp.f phfit2.f photo.f pileup.f projct.f \
			rdaped.f reflct.f smdem0.f smdem1.f smdem2.f srcut.f \
			sresc.f sumape.f sumdem.f tamma.f taufunc.f tbabs.f \
			tbgrain.f tblint.f tbvabs.f therm.f trns.f xeq.f \
			xneq.f xnneq.f xredge.f xrtefa.f xsabsc.f xsabsori.f \
			xsabsp.f xsabsv.f xsabsw.f xsaped.f xsatbl.f xsbbrd.f \
			xsbexrav.f xsbexriv.f xsblbd.f xsbmc.f xsbplw.f \
			xsbrms.f xsbrmv.f xscabs.f xscflw.f xscnst.f xscred.f \
			xscycl.f xsdili.f xsdiskpn.f xsdskb.f xsdust.f \
			xsedge.f xsedov.f xseq.f xsetbl.f xsexp.f xsgaul.f \
			xsgrbm.f xsgsmt.f xshecu.f xshrfl.f xslaor.f xslorz.f \
			xslsmt.f xsmeka.f xsmekl.f xsmkcf.f xsmtbl.f xsneq.f \
			xsneqs.f xsnneq.f xsntch.f xsnteea.f xsp1tr.f xspegp.f \
			xspexrav.f xspexriv.f xsphab.f xsplab.f xsplco.f \
			xsposm.f xspwlw.f xsrays.f xsred.f xsrefsch.f \
			xsshock.f xssmdg.f xsspln.f xssssi.f xsstep.f xstitg.f \
			xsvape.f xsvcfl.f xsvmcf.f xsvmek.f xsvmkl.f xsvphb.f \
			xsvrys.f xswnab.f xsxirf.f xszabp.f xszabs.f xszbod.f \
			xszbrm.f xszedg.f xszgau.f xszhcu.f xszphb.f xszplw.f \
			xszvab.f xszvfe.f xszvph.f xszwnb.f ztbabs.f

# C Flags peculiar to this directory
LOC_CFLAGS	=	-I${LHEA_INC}/
#-------------------------------------------------------------------------------
# End compilation-related macros
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# Begin internal library macros
#-------------------------------------------------------------------------------
# Base name for library internal to this package
THISLIB_ROOT	=	xspec

# Full name for static library internal to this package
THISLIB		=	${BLDLIB}/lib${THISLIB_ROOT}.a
#-------------------------------------------------------------------------------
# End internal library macros
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# Begin public targets
#-------------------------------------------------------------------------------
default: ${THISLIB} insert

all: 
	@${MAKE} default clean LHEA_INC="${BLDINC}"

install: 

clean: 
	-rm -f *.o

distclean: clean
	-rm -f object-list
	-rm -f ${THISLIB}
#-------------------------------------------------------------------------------
# End public targets
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# Begin internal library targets
#-------------------------------------------------------------------------------

${THISLIB} :: ${CSRC}
	@${MAKE} ${?:.c=.o}

${THISLIB} :: ${FSRC}
	@${MAKE} ${?:.f=.o}

${THISLIB} :: ../../../inc/status.codes
	@${MAKE} xssssi.o

${THISLIB} :: ../../inc/xspec.inc
	@${MAKE} cevmkl.o clcmek.o cluster.o ldaped.o ldpfil.o make_psf.o \
		pflbol.o pileup.o projct.o reflct.o smdem0.o smdem1.o smdem2.o \
		sumdem.o tblint.o tbvabs.o xsabsori.o xsaped.o xsatbl.o \
		xsbexrav.o xsbexriv.o xsgsmt.o xslaor.o xslsmt.o xsmtbl.o \
		xsnteea.o xspexrav.o xspexriv.o xsrays.o xsvcfl.o xszgau.o \
		xszplw.o

${THISLIB} :: ${LHEA_INC}/cfortran.h
	@${MAKE} gisres.o gisresf.o

${THISLIB} :: func.inc
	@${MAKE} fgunc.o fpunc.o

${THISLIB} :: meka.inc
	@${MAKE} meksub.o

${THISLIB} :: mekal.inc
	@${MAKE} fmekal.o

${THISLIB} :: xrtrsp.inc
	@${MAKE} ea.o

object-files: ${THISLIB}

insert: ${BLDLIB}
	@if [ -s object-list ]; then \
		objects=`cat object-list | sort | uniq | tr '\012' ' '`; \
		${AR} ruv ${THISLIB} $$objects; status=$$?; \
		if [ $$status -ne 0 ]; then exit $$status; \
		else rm -f object-list; fi; \
	fi

# Use this target if you delete object files by hand, to tell
# the Makefile they were deleted.
reset-object-list: 
	rm -f object-list; ls *.o > object-list 2> /dev/null
#-------------------------------------------------------------------------------
# End internal library targets
#-------------------------------------------------------------------------------

cevmkl.o: ../../inc/xspec.inc
clcmek.o: ../../inc/xspec.inc
cluster.o: ../../inc/xspec.inc
ea.o: xrtrsp.inc
fgunc.o: func.inc
fmekal.o: mekal.inc
fpunc.o: func.inc
gisres.o: ${LHEA_INC}/cfortran.h
gisresf.o: ${LHEA_INC}/cfortran.h
ldaped.o: ../../inc/xspec.inc
ldpfil.o: ../../inc/xspec.inc
make_psf.o: ../../inc/xspec.inc
meksub.o: meka.inc
pflbol.o: ../../inc/xspec.inc
pileup.o: ../../inc/xspec.inc
projct.o: ../../inc/xspec.inc
reflct.o: ../../inc/xspec.inc
smdem0.o: ../../inc/xspec.inc
smdem1.o: ../../inc/xspec.inc
smdem2.o: ../../inc/xspec.inc
sumdem.o: ../../inc/xspec.inc
tblint.o: ../../inc/xspec.inc
tbvabs.o: ../../inc/xspec.inc
xsabsori.o: ../../inc/xspec.inc
xsaped.o: ../../inc/xspec.inc
xsatbl.o: ../../inc/xspec.inc
xsbexrav.o: ../../inc/xspec.inc
xsbexriv.o: ../../inc/xspec.inc
xsgsmt.o: ../../inc/xspec.inc
xslaor.o: ../../inc/xspec.inc
xslsmt.o: ../../inc/xspec.inc
xsmtbl.o: ../../inc/xspec.inc
xsnteea.o: ../../inc/xspec.inc
xspexrav.o: ../../inc/xspec.inc
xspexriv.o: ../../inc/xspec.inc
xsrays.o: ../../inc/xspec.inc
xssssi.o: ../../../inc/status.codes
xsvcfl.o: ../../inc/xspec.inc
xszgau.o: ../../inc/xspec.inc
xszplw.o: ../../inc/xspec.inc
#-------------------------------------------------------------------------------
# Begin utility targets
#-------------------------------------------------------------------------------

# Create any necessary directories
${BLDLIB}: 
	mkdir $@

# Dummy target to force a target to be out of date
force: 
#-------------------------------------------------------------------------------
# End utility targets
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
# Rules for compilations
#-------------------------------------------------------------------------------

.SUFFIXES: 

.SUFFIXES: .c .f .o

.c.o: 
	${CC} -c ${LOC_CFLAGS} ${CFLAGS} $<
	@echo $@ >> object-list

.f.o: 
	${FC} -c ${FFLAGS} $<
	@echo $@ >> object-list
