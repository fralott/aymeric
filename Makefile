mon_obu_main: mon_obu_subs.o 
LDLIBS = -lnumer_rec -lslatec 
#LDLIBS = -lnumer_rec_dbl -lslatec_dbl 
#FC = gfortran_4
FC = gfortran

#FFLAGS = -ffree-form -I../../num_recip -L../../num_recip -L../../Slatec -mcmodel=large 
#FFLAGS = -ffree-form -I../../num_recip -L../../num_recip -L../../Slatec -mcmodel=large -fdefault-real-8 -Wunused-parameter -Wall -fcheck=bounds
FFLAGS = -ffree-form -I../num_recip -L../num_recip -L../Slatec -mcmodel=large -fdefault-real-8 -Wunused-parameter -Wall -fcheck=bounds
 

clean:
	\rm -rf *.o *.mod mon_obu_main *.f *.dat fort.* 54* 56* file_* *.nml *.f90
