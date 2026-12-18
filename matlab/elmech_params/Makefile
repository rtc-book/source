sources = $(shell find . -type f -name '*.m')
targets = $(shell find . -type f \( -name '*.dat' -o -name '*.mat' \) ! -name '*_examples.mat')

$(info $$sources is [${sources}])
$(info $$targets is [${targets}])

.PHONY: all

all: $(targets)

%.mat: $(sources) ../+elmech/elmech.m
	cd $(dir $@) && matlab -nosplash -nodesktop -nodisplay -r 'make;exit'

# The worked examples' frozen set, made from its JSON with Python.
elmech_params_T1a_examples.mat: T1a-examples-parameters.json make_examples.py
	python3 make_examples.py
