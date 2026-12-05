# This makefile creates symbolic links to the header files in $(incpath)

include $(srcpath)/makeoptions.mk

#####

incobjs = mcfunc.hpp mctime.hpp mclapack.hpp \
          mcop.hpp mcboost.hpp mcprofil.hpp mcfilib.hpp \
          fdiff.hpp bdiff.hpp tdiff.hpp mcfadbad.hpp ocbase.hpp \
	  interval.hpp mccormick.hpp specbnd.hpp \
	  supmodel.hpp pwcu.hpp pwlu.hpp \
	  ellipsoid.hpp ellimage.hpp polimage.hpp \
	  polymodel.hpp tmodel.hpp cmodel.hpp smon.hpp scmodel.hpp sicmodel.hpp \
	  ffdep.hpp ffinv.hpp ffunc.hpp ffexpr.hpp slift.hpp spoly.hpp spolybnd.hpp squad.hpp \
	  fflin.hpp ffpwlu.hpp ffspoly.hpp ffvect.hpp ffcustom.hpp \
	  ffhome.hpp ffextern.hpp ffdagext.hpp ffmap.hpp ann.hpp ffmlp.hpp annfit.hpp kan.hpp kanfit.hpp netio.hpp ffdet.hpp ffsymmat.hpp 

#####

install: dispInstall
	@for INC in $(incobjs); do \
		if test ! -e $(incpath)/$$INC; then \
			echo creating symbolic link to header file $$INC; \
			cd $(incpath); ln -s $(mcpath)/$$INC $$INC; \
		fi; \
	done
	@echo

dispInstall:
	@echo
	@(echo '***Installing MC++ library (ver.' $(version)')***')
	@echo

#####

uninstall: dispUninstall
	cd $(incpath); rm -f $(incobjs)

dispUninstall:
	@echo
	@(echo '***Uninstalling MC++ library (ver.' $(version)')***')
	@echo
