Bond Orientation order parameter q_l, where l can be 1,2,3..,6 etc
This cose is for l=2 , but one can change l value in the top of the code.

code: q2.c

compilation(need gsl library):  gcc q2.c -lgsl -lgslcblas -lm

execution: ./a.out N iframe

See run_q2.sh

This code need to read Dump-file-series [a] (See the code where it reads)
Output will be saved in a folder with filename q2_frame”n”.dat where q2 of each particles are listed for particle id 1-N
