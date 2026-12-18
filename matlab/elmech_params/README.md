# Target system parameters

Each target system's parameters are in a MATLAB data file, `elmech_params_<system>.mat`, and the same values in a JSON file, `<system>-parameters.json`. Loading a `.mat` file in MATLAB with `load(filename)` gives two structures: `p`, the parameters (for instance, `p.J` for the inertia), and `p_doc`, a description of each one.

These files hold the current best estimates. They can change when a system is measured again.

## The worked examples' parameters

The book's worked examples for the T1a (section 7.6, section 8.5, lab 8 and the chapter 8 problems) were computed with the T1a estimate of July 2023. Its values are in `elmech_params_T1a_examples.mat` and `T1a-examples-parameters.json`, which don't change, so the examples' numbers can be reproduced after the current estimate changes. `p_doc.source` says where each value came from.

`make_examples.py` makes `elmech_params_T1a_examples.mat` from `T1a-examples-parameters.json`. It needs Python with SciPy. The other `.mat` files are made by `make.m` in MATLAB.

In Python, the `rtcbook` package has both T1a sets: `rtcbook.parameters("T1a")` and `rtcbook.parameters("T1a", examples=True)`.
