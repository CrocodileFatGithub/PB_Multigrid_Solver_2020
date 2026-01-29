OBJ= PB_trial.o

ABA2d_G_fftw3:$(OBJ)
	cc $(OBJ) -o  PB_trial -lstdc++ -lm -L/export/home/duanchao/fftw3/lib -lfftw3 -O2 -I /export/data2/opt/include `/export/data2/opt/bin/gsl-config --libs-without-cblas` -L/export/data2/opt/lib -lgslcblas 

ABA2d_G_fftw3.o:PB_trial
	cc -O -c  PB_trial -std=c++99

              
