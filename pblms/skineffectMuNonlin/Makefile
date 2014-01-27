include ../../rules.mk
include ../../make.inc

OS      = $(shell uname)

F90	= $(DARYL_F90)
FFLAGS	= $(DARYL_F90FLAGS)

CC	= $(DARYL_CC)
CFLAGS	= $(DARYL_CFLAGS)

FINCLUDE= -I ../../nonlin/include/ \
	  -I ../../global/include/ \
	  -I ../../linalg/include/ \
	  -I ../../kernel/include/ \
	  -I ../../graph/include/ \
	  -I ../../eqns/Maxwell/include/ 

LDFLAGS	= -L../../nonlin/lib/ -lnonlin \
	  -L../../eqns/Maxwell/lib/ -lmx3d \
	  -L../../kernel/lib/ -lkernel \
	  $(ANN_LIB) -lstdc++ -lgcc_eh \
          -L../../graph/lib/ -lgraph \
	  -L../../linalg/lib/ -llinalg \
	  -L../../global/lib/ -lglobal \

ifeq ($(PARDISO_PRJ),1)
	LDFLAGS += $(PARDISO_LIB)
	
else ifeq ($(PARDISO_MKL),1)
	ifeq ($(OS),Darwin)
		LDFLAGS += -L$(MKLROOT)/lib/ -lmkl_intel_lp64 -lmkl_sequential -lmkl_lapack95_lp64 -lmkl_core -lpthread -lgfortran -lm
	else
		LDFLAGS += -L$(MKLROOT)/lib/intel64/ -lmkl_intel_lp64 -lmkl_sequential -lmkl_lapack95_lp64 -lmkl_core -lpthread -lgfortran -lm
	endif
else
	LDFLAGS += $(BLAS_LIB) $(LAPACK) -lgfortran -lm 
endif

ifeq ($(OS),Darwin)
	LDFLAGS += $(UMFPACK_LIB) $(AMD_LIB) $(CHOLMOD_LIB) $(COLAMD_LIB) $(CCOLAMD_LIB) $(CAMD_LIB) $(UFCONFIG_LIB) $(BLAS_LIB) $(LAPACK) 
else
	LDFLAGS += $(UMFPACK_LIB) $(AMD_LIB) $(CHOLMOD_LIB) $(COLAMD_LIB) $(CCOLAMD_LIB) $(CAMD_LIB) $(UFCONFIG_LIB) $(BLAS_LIB) $(LAPACK) -lrt
endif

ifeq ($(METIS),1)
	LDFLAGS += $(METIS_LIB)
endif

DESTBIN	= ./bin

DESTQUAD= ./quad

PROGRAM	= Daryl.exe

OBJS	= UserDefine.o

INCLUDE = ../include/

mod:  $(OBJS)
	cp *.mod $(INCLUDE)

ifeq ($(MAXWELL),1)
maxwell: UserDefine.o Daryl.o
	 @echo ""
	 @echo "COMPILATION"
	 $(F90) -o $(PROGRAM) Daryl.o UserDefine.o $(LDFLAGS)
	 @echo ""
	 @echo "INSTALLATION"	
	 mkdir -p $(DESTBIN) $(DESTQUAD) sol
	 cp $(PROGRAM) $(DESTBIN)
	 cp ../../main/Daryl.py ../../main/rules.py ../../eqns/Maxwell/src/DarylUI.py ../../postproc/bin/sol2vtk ../../postproc/bin/sol2vu $(DESTBIN)
	 cp ../../kernel/data/*.dat $(DESTQUAD)
endif 

Daryl.o:../../main/Daryl.f90 UserDefine.o
	$(F90) -c $(FFLAGS) ../../main/Daryl.f90 $(FINCLUDE)
	
UserDefine.o:./UserDefine.f90
	 $(F90) -c $(FFLAGS) ./UserDefine.f90 $(FINCLUDE)

clean:
	rm -f -r *.o *.mod *.exe

purge:
	rm -f -r *.o *.mod *.exe $(INCLUDE)*.mod $(DESTQUAD) $(DESTBIN)
