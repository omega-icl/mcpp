PATH_MC = $(shell cd ../../ ; pwd)

# Compilation options
include $(PATH_MC)/src/makeoptions.mk

#####

all: DAG_doxygen DAG_unittests DAG_compose DAG_differentiate DAG_evaluate DAG_analyze DAG_external DAG_store DAG_linear_operator DAG_sparsead_scaling DAG_tangent DAG_adjoint DAG_doxygen_hooks DAG_doxygen_map DAG_dagext_home DAG_reval_univariate DAG_reval_nan DAG_pwlu DAG_det DAG_logdet DAG_trinv DAG_eig

DAG_doxygen : DAG_doxygen.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_unittests : DAG_unittests.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_compose : DAG_compose.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_differentiate : DAG_differentiate.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_evaluate : DAG_evaluate.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_analyze : DAG_analyze.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_external : DAG_external.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_store : DAG_store.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_linear_operator : DAG_linear_operator.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_sparsead_scaling : DAG_sparsead_scaling.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_dagext_home : DAG_dagext_home.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_tangent : DAG_tangent.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_adjoint : DAG_adjoint.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_doxygen_hooks : DAG_doxygen_hooks.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_doxygen_map : DAG_doxygen_map.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_reval_univariate : DAG_reval_univariate.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_reval_nan : DAG_reval_nan.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_pwlu : DAG_pwlu.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_det : DAG_det.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_logdet : DAG_logdet.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_trinv : DAG_trinv.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

DAG_eig : DAG_eig.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

%.o: %.cpp
	$(CPP) -c $(FLAG_CPP) $(FLAG_MC) $(INC_MC) $< -o $@

#####

graph : gendot gensvg

gendot :
	dot -Tpng -O $(shell ls *.dot)

gensvg :
	@for FILE in $(shell ls *.png); do \
	  echo $$FILE; \
	  convert -resize 70% $$FILE $$FILE; \
	  (display $$FILE &); \
	done

#####

clean :
	rm -f DAG_doxygen DAG_unittests DAG_compose DAG_differentiate DAG_evaluate DAG_analyze DAG_external DAG_store DAG_linear_operator DAG_sparsead_scaling DAG_tangent DAG_adjoint DAG_doxygen_hooks DAG_doxygen_map DAG_dagext_home DAG_reval_univariate DAG_reval_nan DAG_pwlu DAG_det DAG_logdet DAG_trinv DAG_eig
	rm -f *.o *.out *.eps *.dot *.png *.lp *~

