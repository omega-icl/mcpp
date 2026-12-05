PATH_MC = $(shell cd ../../ ; pwd)

# Compilation options
include $(PATH_MC)/src/makeoptions.mk

#####

TESTS = SPOLY-TEST SPOLY-CHECK SLIFT-CHECK NDEBUG-CHECK SPOLYBND-CHECK SMODEL-MIXED-CHECK FFSPOLY-CHECK SPOLYREL-CHECK POLYBND-TEST \
        SQUAD-CHECK SQUAD-TEST SCM-QUAD-2D

all: $(TESTS)

$(TESTS) : % : %.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC) -pthread

%.o: %.cpp
	$(CPP) -c $(FLAG_CPP) $(FLAG_MC) $(INC_MC) $< -o $@

#####

# The checks exit non-zero when one of them fails (SPOLY-TEST, SQUAD-TEST and SCM-QUAD-2D are demonstrations: they
# only print)
check : SPOLY-CHECK SLIFT-CHECK NDEBUG-CHECK SPOLYBND-CHECK SMODEL-MIXED-CHECK FFSPOLY-CHECK SPOLYREL-CHECK POLYBND-TEST \
        SQUAD-CHECK
	./SPOLY-CHECK
	./SLIFT-CHECK
	./NDEBUG-CHECK
	./SPOLYBND-CHECK
	./SMODEL-MIXED-CHECK
	./FFSPOLY-CHECK
	./SPOLYREL-CHECK
	./POLYBND-TEST
	./SQUAD-CHECK

#####

clean :
	rm -f $(TESTS)
	-(rm -f *.o *.out *.eps *.dot *.svg *.lp *~)
