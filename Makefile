#-------------------------------------------------------
# MAKE FILE FOR XMC 
# ------------------------------------------------------


INC=		-I${PGPLOT_INC_DIR} -I${CFIO_INC_DIR}
LHEASOFT=	xspec
RGSMCDIR = ${XMCDIR}rgs_mc
EPICMCDIR = ${EPICDIR}epic_mc
ACISMCDIR = acis_mc
TOYMCDIR = ${XMCDIR}toy_mc
#CHANDRAMCDIR = ${XMCDIR}chandra_mc
XMMMCLIB = lib/xmm_mc.a
XMCLIB= lib/xmc.a
#HEADERS= model_fit/model_fit.h rgs_mc/rgs_mc.h rgs_mc/rgs.h model_fit/usermodel.h chandra_mc/chandra.h epic_mc/epic.h

HEADERS= model_fit/model_fit.h rgs_mc/rgs_mc.h rgs_mc/rgs.h model_fit/usermodel.h epic_mc/epic.h acis_mc/acis.h

UNAME := $(shell uname)
COMMA := ,
#CC=		gcc
#FC=		g77
#CC=		mpicc
#FC=		mpif77
CFLAGS=         -fpic -g -W -Dg77Fortran=1 -std=gnu89 -Wno-error=implicit-function-declaration -Wno-implicit-function-declaration -Wno-error=return-mismatch -Wno-return-mismatch
FFLAGS=		-fpic -g -Dg77Fortran=1 -std=legacy -fallow-argument-mismatch
# Give install_name_tool room to expand Darwin dylib install names after link.
DARWIN_HEADERPAD = $(if $(filter Darwin,$(UNAME)),-Wl$(COMMA)-headerpad_max_install_names,)
LFLAGS=         ${LF1} ${DARWIN_HEADERPAD}
# Optional directories may be empty on modern macOS; emit -L/-I only when present.
PNG_LDFLAG = $(if $(strip ${PNGDIR}),-L${PNGDIR},)
X11_LDFLAG = $(if $(strip ${X11DIR}),-L${X11DIR},)
READLINE_LDFLAG = $(if $(strip ${READLINEDIR}),-L${READLINEDIR},)
# Modern macOS XSPEC dylibs may resolve readline through @rpath.
READLINE_RPATH = $(if $(filter Darwin,$(UNAME)),$(if $(strip ${READLINEDIR}),-Wl$(COMMA)-rpath$(COMMA)${READLINEDIR},),)
# Modern HEASoft dylibs can depend on sibling libraries through @rpath.
HEASOFT_RPATH = $(if $(filter Darwin,$(UNAME)),$(if $(strip ${XSFUNC}),-Wl$(COMMA)-rpath$(COMMA)${XSFUNC},),)
MALLOC_INC_FLAG = $(if $(strip ${MALLOC_INC_DIR}),-I${MALLOC_INC_DIR},)
#LDFLAGS=        -L${PGPLOT_DIR} -lcpgplot -lpgplot -L${PNGDIR} -lpng -L${PNGDIR} -lz -L${X11DIR} -lX11 -lm -L${READLINEDIR} -lreadline -L${CFIODIR} -lcfitsio  ${LEXTRA1} ${LEXTRA2} ${LEXTRA3} ${LEXTRA4} ${MARXLIBDIR}/libmarx.a ${MARXLIBDIR}/libjdfits.a ${MARXLIBDIR}/libpfile.a ${MARXLIBDIR}/libjdmath.a 

LDFLAGS=        -L${PGPLOT_DIR} -l${CPGPLOTLIB} -l${PGPLOTLIB} ${PNG_LDFLAG} -lpng ${PNG_LDFLAG} -lz ${X11_LDFLAG} -lX11 -lm ${READLINE_RPATH} ${READLINE_LDFLAG} -lreadline ${LEXTRA1} ${LEXTRA2} ${LEXTRA3} ${LEXTRA4} ${HEASOFT_RPATH} -L${XSFUNC} -lXSFunctions -lXSUtil -lXSModel -lXS -l${CFITSIOLIB} -l${CCFITSLIB} -l${WCSLIB} #-L${GFORTLIBDIR} -lgfortran

XSPEC= lib/lenact.o lib/lunlst.o lib/udmget.o lib/xsftop.o lib/clnfln.o lib/trfnam.o lib/alf.o lib/extra.o lib/xwrite.o \
lib/atdata.o \
lib/bb.o \
lib/bbm.o \
lib/c6mekl.o \
lib/c6pmekl.o \
lib/c6pvmkl.o \
lib/c6vmekl.o \
lib/cemekl.o \
lib/cevmkl.o \
lib/clcmek.o \
lib/compbb.o \
lib/compls.o \
lib/compst.o \
lib/cont.o \
lib/disk.o \
lib/diskm.o \
lib/disko.o \
lib/ea.o \
lib/erebin.o \
lib/fbg.o \
lib/fespecs.o \
lib/fgunc.o \
lib/fmekal.o \
lib/fninit.o \
lib/fpunc.o \
lib/gaunt.o \
lib/gphoto.o \
lib/grad.o \
lib/inibin.o \
lib/kummr.o \
lib/ldaped.o \
lib/ldpfil.o \
lib/make_psf.o \
lib/meksub.o \
lib/pflbol.o \
lib/pfltmp.o \
lib/phfit2.o \
lib/photo.o \
lib/pileup.o \
lib/rdaped.o \
lib/reflct.o \
lib/smdem0.o \
lib/smdem1.o \
lib/smdem2.o \
lib/srcut.o \
lib/sresc.o \
lib/sumape.o \
lib/sumdem.o \
lib/tamma.o \
lib/taufunc.o \
lib/tbabs.o \
lib/tbgrain.o \
lib/tblint.o \
lib/tbvabs.o \
lib/therm.o \
lib/trns.o \
lib/xeq.o \
lib/xneq.o \
lib/xnneq.o \
lib/xredge.o \
lib/xrtefa.o \
lib/xsabsc.o \
lib/xsabsori.o \
lib/xsabsp.o \
lib/xsabsv.o \
lib/xsabsw.o \
lib/xsaped.o \
lib/xsatbl.o \
lib/xsbbrd.o \
lib/xsbexrav.o \
lib/xsbexriv.o \
lib/xsblbd.o \
lib/xsbmc.o \
lib/xsbplw.o \
lib/xsbrms.o \
lib/xsbrmv.o \
lib/xscabs.o \
lib/xscflw.o \
lib/xscnst.o \
lib/xscred.o \
lib/xscycl.o \
lib/xsdili.o \
lib/xsdskb.o \
lib/xsdust.o \
lib/xsedge.o \
lib/xsedov.o \
lib/xseq.o \
lib/xsetbl.o \
lib/xsexp.o \
lib/xsgaul.o \
lib/xsgrbm.o \
lib/xsgsmt.o \
lib/xshecu.o \
lib/xshrfl.o \
lib/xslaor.o \
lib/xslorz.o \
lib/xslsmt.o \
lib/xsmeka.o \
lib/xsmekl.o \
lib/xsmkcf.o \
lib/xsmtbl.o \
lib/xsneq.o \
lib/xsneqs.o \
lib/xsnneq.o \
lib/xsntch.o \
lib/xsnteea.o \
lib/xsp1tr.o \
lib/xspegp.o \
lib/xspexrav.o \
lib/xspexriv.o \
lib/xsphab.o \
lib/xsplab.o \
lib/xsplco.o \
lib/xsposm.o \
lib/xspwlw.o \
lib/xsrays.o \
lib/xsred.o \
lib/xsrefsch.o \
lib/xsshock.o \
lib/xssmdg.o \
lib/xsspln.o \
lib/xsstep.o \
lib/xstitg.o \
lib/xsvape.o \
lib/xsvcfl.o \
lib/xsvmcf.o \
lib/xsvmek.o \
lib/xsvmkl.o \
lib/xsvphb.o \
lib/xsvrys.o \
lib/xswnab.o \
lib/xsxirf.o \
lib/xszabp.o \
lib/xszabs.o \
lib/xszbod.o \
lib/xszbrm.o \
lib/xszedg.o \
lib/xszgau.o \
lib/xszhcu.o \
lib/xszphb.o \
lib/xszplw.o \
lib/xszvab.o \
lib/xszvfe.o \
lib/xszvph.o \
lib/xszwnb.o \
lib/ztbabs.o \
lib/xsdiskpn.o

#OTHERLIB= lib/usermodel.o lib/cmfunc.o lib/make_model.o \
#	lib/erfcc.o \
#	lib/gasdev.o  \
#	lib/resonantscatter.o lib/resonantscattersetup.o lib/hydro.o \
#	lib/particlemontecarlo.o lib/particlemontecarlo_chandra.o \
#	lib/epic_backgroundmontecarlo.o \
#	lib/photoion.o lib/phsi.o lib/phxi.o \
#	lib/miabs.o lib/siabs.o lib/xiabs.o lib/neutral.o lib/vneutral.o \
#	lib/kstest.o lib/sort.o lib/sortfloat.o lib/combine.o  \
#	lib/amoeba.o lib/callmodel.o lib/output.o lib/rgs_mc_init.o \
#	lib/chandra_mc_init.o \
#	lib/mc_cut_sas.o lib/mc_cut_chandra.o lib/mc_cut_epic.o \
#	lib/rgs_mc.o lib/toy_mc.o lib/toy_mc_init.o \
#	lib/epic_mc.o lib/epic_mc_init.o lib/adaptivebin.o \
#	lib/hunt.o lib/find.o lib/ran1.o lib/nrutil.o lib/xmc_random.o

#OTHERLIB= lib/usermodel.o lib/cmfunc.o lib/make_model.o \
#lib/erfcc.o \
#	lib/gasdev.o  \
#	lib/resonantscatter.o lib/resonantscattersetup.o lib/hydro.o \
#	lib/particlemontecarlo.o \
#	lib/epic_backgroundmontecarlo.o \
# 	lib/photoion.o lib/phsi.o lib/phxi.o \
# 	lib/miabs.o lib/siabs.o lib/xiabs.o lib/neutral.o lib/vneutral.o \
#	lib/kstest.o lib/sort.o lib/sortfloat.o lib/combine.o  \
#	lib/amoeba.o lib/callmodel.o lib/output.o lib/rgs_mc_init.o \
#	lib/mc_cut_sas.o lib/mc_cut_epic.o \
#	lib/rgs_mc.o lib/toy_mc.o lib/toy_mc_init.o \
#	lib/epic_mc.o lib/epic_mc_init.o lib/adaptivebin.o \
#	lib/hunt.o lib/find.o lib/ran1.o lib/nrutil.o lib/xmc_random.o

OTHERLIB= lib/usermodel.o lib/cmfunc.o lib/make_model.o \
lib/erfcc.o \
	lib/gasdev.o  \
	lib/resonantscatter.o lib/resonantscattersetup.o lib/hydro.o \
	lib/particlemontecarlo.o \
	lib/epic_backgroundmontecarlo.o \
	lib/kstest.o lib/sort.o lib/sortfloat.o lib/combine.o  \
	lib/amoeba.o lib/callmodel.o lib/output.o lib/rgs_mc_init.o \
	lib/mc_cut_sas.o lib/mc_cut_epic.o \
	lib/rgs_mc.o lib/toy_mc.o lib/toy_mc_init.o \
	lib/epic_mc.o lib/epic_mc_init.o lib/adaptivebin.o \
	lib/hunt.o lib/find.o lib/ran1.o lib/nrutil.o lib/xmc_random.o \
	lib/mc_cut_acis.o lib/acis_mc.o lib/acis_mc_init.o \
	lib/acis_backgroundmontecarlo.o lib/bilinear.o



xmcx:	lib/model_fit.o  ${OTHERLIB} ${XSPEC}
	${FC} $(LFLAGS) -o $@ lib/model_fit.o ${OTHERLIB} ${XSPEC} $(LIB) \
	$(LDFLAGS) 
	@# On macOS, HEASoft WCS dylibs may advertise an install name without a matching symlink.
		@if [ "`uname`" = "Darwin" ]; then \
			wcs_dylib="$${HEADAS%/}/lib/lib$${WCSLIB}.dylib"; \
			wcs_install_name=`printf '%s\n' "$${WCSLIB}" | sed 's/^\(wcs\.[0-9][0-9]*\).*/lib\1.dylib/'`; \
			if [ "$$wcs_install_name" = "$$WCSLIB" ]; then \
				wcs_install_name="lib$${WCSLIB}.dylib"; \
		fi; \
		if command -v install_name_tool >/dev/null 2>&1 && [ -e xmcx ] && [ -e "$$wcs_dylib" ] && otool -L xmcx 2>/dev/null | grep -q "$$wcs_install_name"; then \
				install_name_tool -change "$$wcs_install_name" "$$wcs_dylib" xmcx; \
			fi; \
		fi
		mv xmcx bin/xmc

mkdetmap:	lib/mkdetmap.o  lib/bilinear.o
	${FC} $(LDFLAGS) -o $@ lib/mkdetmap.o lib/bilinear.o $(LIB) \
	${LDFLAGS}


lib/mkdetmap.o:  $(ACISMCDIR)/mkdetmap.c ${HEADERS}
	$(COMPILE.c) ${INC} -o $@ $(ACISMCDIR)/mkdetmap.c

lib/bilinear.o:  $(ACISMCDIR)/bilinear.c ${HEADERS}
	$(COMPILE.c) -o $@ $(ACISMCDIR)/bilinear.c

lib/acis_mc_init.o:  $(ACISMCDIR)/acis_mc_init.c ${HEADERS}
	$(COMPILE.c) -I${CFIO_INC_DIR} -o $@ $(ACISMCDIR)/acis_mc_init.c

lib/acis_mc.o:  $(ACISMCDIR)/acis_mc.c ${HEADERS}
	$(COMPILE.c) -I${CFIO_INC_DIR} -o $@ $(ACISMCDIR)/acis_mc.c

lib/acis_backgroundmontecarlo.o: ${ACISMCDIR}/acis_backgroundmontecarlo.c ${HEA\
DERS}
	$(COMPILE.c) ${INC} -o $@ ${ACISMCDIR}/acis_backgroundmontecarlo.c

lib/mc_cut_acis.o:  $(ACISMCDIR)/mc_cut_acis.c ${HEADERS}
	$(COMPILE.c) -o $@ $(ACISMCDIR)/mc_cut_acis.c

lib/model_fit.o:  model_fit/model_fit.c ${HEADERS}
	$(COMPILE.c) ${INC} -o lib/model_fit.o model_fit/model_fit.c

lib/usermodel.o:  model_fit/usermodel.c ${HEADERS}
	$(COMPILE.c) ${INC} -o lib/usermodel.o model_fit/usermodel.c

lib/make_model.o:  model_fit/make_model.c ${HEADERS}
	$(COMPILE.c) ${INC} -o lib/make_model.o model_fit/make_model.c

lib/cmfunc.o:  model_fit/cmfunc.c ${HEADERS}
	$(COMPILE.c) ${INC} -o lib/cmfunc.o model_fit/cmfunc.c

lib/particlemontecarlo.o:  ${RGSMCDIR}/particlemontecarlo.c ${HEADERS}
	$(COMPILE.c) -o lib/particlemontecarlo.o ${RGSMCDIR}/particlemontecarlo.c
	ar rv $(XMMMCLIB) lib/particlemontecarlo.o

#lib/particlemontecarlo_chandra.o: ${CHANDRAMCDIR}/particlemontecarlo.c ${HEADERS}
#	$(COMPILE.c) -o lib/particlemontecarlo_chandra.o ${CHANDRAMCDIR}/particlemontecarlo.c

lib/epic_backgroundmontecarlo.o: ${EPICMCDIR}/epic_backgroundmontecarlo.c ${HEADERS}
	$(COMPILE.c) -o lib/epic_backgroundmontecarlo.o ${EPICMCDIR}/epic_backgroundmontecarlo.c

lib/resonantscattersetup.o:  model_fit/resonantscattersetup.c ${HEADERS}
	$(COMPILE.c) -o lib/resonantscattersetup.o model_fit/resonantscattersetup.c

lib/resonantscatter.o:  model_fit/resonantscatter.c ${HEADERS}
	$(COMPILE.c) -o lib/resonantscatter.o model_fit/resonantscatter.c

lib/hydro.o:  model_fit/hydro.c ${HEADERS}
	$(COMPILE.c) -o lib/hydro.o model_fit/hydro.c

lib/output.o:  model_fit/output.c ${HEADERS}
	$(COMPILE.c) ${INC} -o lib/output.o model_fit/output.c

lib/callmodel.o:  model_fit/callmodel.c ${HEADERS}
	$(COMPILE.c) -o lib/callmodel.o model_fit/callmodel.c 

lib/rgs_mc_init.o:	$(RGSMCDIR)/rgs_mc_init.c ${HEADERS}
	$(COMPILE.c) -I${RGSMCDIR} -I${CFIO_INC_DIR} -o $@ $(RGSMCDIR)/rgs_mc_init.c
	ar rv $(XMMMCLIB) lib/rgs_mc_init.o

#lib/chandra_mc_init.o:	$(CHANDRAMCDIR)/chandra_mc_init.c ${HEADERS}
#	$(COMPILE.c) -I${CHANDRAMCDIR} -I${CFIO_INC_DIR} -o $@ $(CHANDRAMCDIR)/chandra_mc_init.c

lib/grating_efficiency.o:  $(RGSMCDIR)/grating_efficiency.c ${HEADERS}
	$(COMPILE.c) -o $@ $(RGSMCDIR)/grating_efficiency.c
	ar rv $(XMMMCLIB) lib/grating_efficiency.o

lib/rgs_mc.o:  $(RGSMCDIR)/rgs_mc.c ${HEADERS}
	$(COMPILE.c) -o $@ $(RGSMCDIR)/rgs_mc.c
	ar rv $(XMMMCLIB) lib/rgs_mc.o

lib/toy_mc.o:  $(TOYMCDIR)/toy_mc.c ${HEADERS}
	$(COMPILE.c) -o $@ $(TOYMCDIR)/toy_mc.c

lib/toy_mc_init.o:  $(TOYMCDIR)/toy_mc_init.c ${HEADERS}
	$(COMPILE.c) -I${CFIO_INC_DIR} -o $@ $(TOYMCDIR)/toy_mc_init.c

lib/epic_mc_init.o:  $(EPICMCDIR)/epic_mc_init.c ${HEADERS}
	$(COMPILE.c) -I${CFIO_INC_DIR} -o $@ $(EPICMCDIR)/epic_mc_init.c

lib/epic_mc.o:  $(EPICMCDIR)/epic_mc.c ${HEADERS}
	$(COMPILE.c) -I${CFIO_INC_DIR} -o $@ $(EPICMCDIR)/epic_mc.c

lib/kstest.o: model_fit/kstest.c ${HEADERS}
	$(COMPILE.c) -o $@ model_fit/kstest.c
	ar rv $(XMCLIB) lib/kstest.o

# lib/photoion.o: xspec/src/spectral/xspec/src/functions/photoion.c ${HEADERS}
# 	$(COMPILE.c) -Ixspec/src/include -I${CFIO_INC_DIR} -Imodel_fit/ -I${MALLOC_INC_DIR} -Dg77Fortran=1 -o $@ xspec/src/spectral/xspec/src/functions/photoion.c
# 	ar rv $(XMCLIB) lib/photoion.o

lib/phsi.o: xspec/src/spectral/xspec/src/functions/phsi.c ${HEADERS}
	$(COMPILE.c) -Ixspec/src/include -I${CFIO_INC_DIR} -Imodel_fit/ ${MALLOC_INC_FLAG} -Dg77Fortran=1 -o $@ xspec/src/spectral/xspec/src/functions/phsi.c
	ar rv $(XMCLIB) lib/phsi.o

lib/phxi.o: xspec/src/spectral/xspec/src/functions/phxi.c ${HEADERS}
	$(COMPILE.c) -Ixspec/src/include -I${CFIO_INC_DIR} -Imodel_fit/ ${MALLOC_INC_FLAG} -Dg77Fortran=1 -o $@ xspec/src/spectral/xspec/src/functions/phxi.c
	ar rv $(XMCLIB) lib/phxi.o

lib/miabs.o: xspec/src/spectral/xspec/src/functions/miabs.c ${HEADERS}
	$(COMPILE.c) -Ixspec/src/include -I${CFIO_INC_DIR} -Imodel_fit/ ${MALLOC_INC_FLAG} -Dg77Fortran=1 -o $@ xspec/src/spectral/xspec/src/functions/miabs.c
	ar rv $(XMCLIB) lib/miabs.o

lib/siabs.o: xspec/src/spectral/xspec/src/functions/siabs.c ${HEADERS}
	$(COMPILE.c) -Ixspec/src/include -I${CFIO_INC_DIR} -Imodel_fit/ ${MALLOC_INC_FLAG} -Dg77Fortran=1 -o $@ xspec/src/spectral/xspec/src/functions/siabs.c
	ar rv $(XMCLIB) lib/siabs.o

lib/xiabs.o: xspec/src/spectral/xspec/src/functions/xiabs.c ${HEADERS}
	$(COMPILE.c) -Ixspec/src/include -I${CFIO_INC_DIR} -Imodel_fit/ ${MALLOC_INC_FLAG} -Dg77Fortran=1 -o $@ xspec/src/spectral/xspec/src/functions/xiabs.c
	ar rv $(XMCLIB) lib/xiabs.o

lib/neutral.o: xspec/src/spectral/xspec/src/functions/neutral.c ${HEADERS}
	$(COMPILE.c) -Ixspec/src/include -I${CFIO_INC_DIR} -Imodel_fit/ ${MALLOC_INC_FLAG} -Dg77Fortran=1 -o $@ xspec/src/spectral/xspec/src/functions/neutral.c
	ar rv $(XMCLIB) lib/neutral.o

lib/vneutral.o: xspec/src/spectral/xspec/src/functions/vneutral.c ${HEADERS}
	$(COMPILE.c) -Ixspec/src/include -I${CFIO_INC_DIR} -Imodel_fit/ ${MALLOC_INC_FLAG} -Dg77Fortran=1 -o $@ xspec/src/spectral/xspec/src/functions/vneutral.c
	ar rv $(XMCLIB) lib/vneutral.o

lib/amoeba.o: model_fit/amoeba.c ${HEADERS}
	$(COMPILE.c) -o $@ model_fit/amoeba.c
	ar rv $(XMCLIB) lib/amoeba.o


lib/adaptivebin.o: model_fit/adaptivebin.c ${HEADERS} model_fit/adaptivebin.h
	$(COMPILE.c) -o $@ model_fit/adaptivebin.c

lib/sort.o: model_fit/sort.c ${HEADERS}
	$(COMPILE.c) -o $@ model_fit/sort.c
	ar rv $(XMCLIB) lib/sort.o

lib/sortfloat.o: model_fit/sortfloat.c ${HEADERS}
	$(COMPILE.c) -o $@ model_fit/sortfloat.c
	ar rv $(XMCLIB) lib/sortfloat.o

lib/combine.o: model_fit/combine.c ${HEADERS}
	$(COMPILE.c) -o $@ model_fit/combine.c
	ar rv $(XMCLIB) lib/combine.o

lib/mc_cut_sas.o:  $(RGSMCDIR)/mc_cut_sas.c ${HEADERS}
	$(COMPILE.c) -o $@ $(RGSMCDIR)/mc_cut_sas.c
	ar rv $(XMMMCLIB) lib/mc_cut_sas.o

#lib/mc_cut_chandra.o:  $(CHANDRAMCDIR)/mc_cut_chandra.c ${HEADERS}
#	$(COMPILE.c) -o $@ $(CHANDRAMCDIR)/mc_cut_chandra.c

lib/mc_cut_epic.o:  $(EPICMCDIR)/mc_cut_epic.c ${HEADERS}
	$(COMPILE.c) -o $@ $(EPICMCDIR)/mc_cut_epic.c

lib/hunt.o:    model_fit/hunt.c ${HEADERS}
	$(COMPILE.c) -o $@ model_fit/hunt.c
	ar rv $(XMMMCLIB) lib/hunt.o

lib/find.o:    model_fit/find.c ${HEADERS}
	$(COMPILE.c) -o $@ model_fit/find.c
	ar rv $(XMMMCLIB) lib/find.o

lib/erfcc.o:    model_fit/erfcc.c ${HEADERS}
	$(COMPILE.c) -o $@ model_fit/erfcc.c
	ar rv $(XMMMCLIB) lib/erfcc.o

lib/nrutil.o:    model_fit/nrutil.c ${HEADERS}
	$(COMPILE.c) -o $@ model_fit/nrutil.c
	ar rv $(XMMMCLIB) lib/nrutil.o

lib/xmc_random.o:  model_fit/xmc_random.c ${HEADERS}
	$(COMPILE.c) -o $@ model_fit/xmc_random.c
	ar rv $(XMMMCLIB) lib/xmc_random.o

lib/gasdev.o:    model_fit/gasdev.c ${HEADERS}
	$(COMPILE.c) -o $@ model_fit/gasdev.c
	ar rv $(XMMMCLIB) lib/gasdev.o

lib/ran1.o:    model_fit/ran1.c ${HEADERS}
	$(COMPILE.c) -o $@ model_fit/ran1.c
	ar rv $(XMMMCLIB) lib/ran1.o


#xspec wrapper for fits opener
lib/xsftop.o:  xspec/src/spectral/xspec/src/FILE/xsftop.f
	$(COMPILE.f) $(FFLAGS)  -o $@ xspec/src/spectral/xspec/src/FILE/xsftop.f

#chops off end of filename
lib/clnfln.o:  xspec/src/spectral/xspec/src/FILE/clnfln.f
	$(COMPILE.f) $(FFLAGS)  -o $@ xspec/src/spectral/xspec/src/FILE/clnfln.f

#memory manager
lib/udmget.o:  xspec/src/xanlib/memory/udmget.c
	$(COMPILE.c) -Ixspec/src/include -o $@ xspec/src/xanlib/memory/udmget.c

#length of a character string
lib/lenact.o:  xspec/src/xanlib/termio/lenact.f
	$(COMPILE.f) $(FFLAGS) -Ixspec/src/include -o $@ xspec/src/xanlib/termio/lenact.f

# dummy print statements
lib/xwrite.o:  xspec/xwrite.f
	$(COMPILE.f) $(FFLAGS) -o $@ xspec/xwrite.f

#translate filename from system independent to system dependent form
lib/trfnam.o:  xspec/src/xanlib/sysdep/trfnam.f
	$(COMPILE.f) $(FFLAGS)  -Ixspec/src/include -o $@ xspec/src/xanlib/sysdep/trfnam.f

#strips leading spaces
lib/alf.o:  xspec/src/xanlib/termio/alf.f
	$(COMPILE.f) $(FFLAGS)  -Ixspec/src/include -o $@ xspec/src/xanlib/termio/alf.f

#logical number manager
lib/lunlst.o:  xspec/src/xanlib/sysdep/lunlst.f
	$(COMPILE.f) $(FFLAGS)  -Ixspec/src/include -o $@ xspec/src/xanlib/sysdep/lunlst.f  

#system dependent junk
lib/extra.o:  xspec/src/xanlib/sysdep/extra.f
	$(COMPILE.f) $(FFLAGS)  -Ixspec/src/include -o $@ xspec/src/xanlib/sysdep/extra.f

lib/%.o:    xspec/src/spectral/xspec/src/functions/%.f
	$(COMPILE.f) $(FFLAGS) -o $@ $<

.c.o:	%.c
	$(COMPILE.c) -o $@ $<
