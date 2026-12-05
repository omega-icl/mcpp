PATH_MC = $(shell cd ../../ ; pwd)

# Compilation options
include $(PATH_MC)/src/makeoptions.mk

#####

TESTS = SPOLY-TEST SPOLY-CHECK SLIFT-CHECK NDEBUG-CHECK SPOLYBND-CHECK SMODEL-MIXED-CHECK FFSPOLY-CHECK SPOLYREL-CHECK POLYBND-TEST

all: $(TESTS)

$(TESTS) : % : %.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC) -pthread

%.o: %.cpp
	$(CPP) -c $(FLAG_CPP) $(FLAG_MC) $(INC_MC) $< -o $@

#####

# The checks exit non-zero when one of them fails (SPOLY-TEST is a demonstration: it only prints)
check : SPOLY-CHECK SLIFT-CHECK NDEBUG-CHECK SPOLYBND-CHECK SMODEL-MIXED-CHECK FFSPOLY-CHECK SPOLYREL-CHECK POLYBND-TEST
	./SPOLY-CHECK
	./SLIFT-CHECK
	./NDEBUG-CHECK
	./SPOLYBND-CHECK
	./SMODEL-MIXED-CHECK
	./FFSPOLY-CHECK
	./SPOLYREL-CHECK
	./POLYBND-TEST

#####

clean :
	rm -f $(TESTS)
	-(rm -f *.o *.out *.eps *.dot *.svg *.lp *~)
