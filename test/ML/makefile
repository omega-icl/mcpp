PATH_MC = $(shell cd ../../ ; pwd)

# Compilation options
include $(PATH_MC)/src/makeoptions.mk

#####

all : test_ANN test_Torch test_ANNFit test_ANN_tangent test_ANN_adjoint test_ANN_grad test_ANN_copy test_ANN_ident test_ANN_home test_ANN_torch test_ANN_onnx test_ANNFit_torch test_ANN_reverse test_KAN test_FFKAN test_KANFit sim_NN

test_ANN : test_ANN.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_Torch : test_Torch.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_ANNFit : test_ANNFit.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_ANN_tangent : test_ANN_tangent.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_ANN_adjoint : test_ANN_adjoint.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_ANN_grad : test_ANN_grad.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_ANN_copy : test_ANN_copy.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_ANN_ident : test_ANN_ident.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_ANN_home : test_ANN_home.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_ANN_torch : test_ANN_torch.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_ANN_onnx : test_ANN_onnx.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_ANNFit_torch : test_ANNFit_torch.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_ANN_reverse : test_ANN_reverse.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_KAN : test_KAN.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_FFKAN : test_FFKAN.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

test_KANFit : test_KANFit.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_MC)

sim_NN : sim_NN.o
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
	rm -f test_ANN test_Torch test_ANNFit test_ANN_tangent test_ANN_adjoint test_ANN_grad test_ANN_copy test_ANN_ident test_ANN_home test_ANN_torch test_ANN_onnx test_ANNFit_torch test_ANN_reverse test_KAN test_FFKAN test_KANFit sim_NN
	-(rm -f *.o *.out *.eps *.dot *.png *.lp *~)
