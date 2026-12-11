Material Point Method for elasto-plastic problems with BSpline basis functions

Possible test-case simulations in /data:
* Dambreak
* Mudflow
* Slide

Run the matlab initialization script of the chosen test case before running.

In there you can set the particle disposition and select the degree and regualrity of the basis functions.

You will also have to modify one line of the main file (main/optim_par_corr.cpp) to read the json file from the chosen test case directory. 

Compile with: "make" in the directory /main

Launch with: "make run"
