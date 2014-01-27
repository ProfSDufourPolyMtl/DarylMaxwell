include ../../rules.mk
include ../../make.inc

F90	= $(DARYL_F90)
FFLAGS	= $(DARYL_F90FLAGS)

CC	= $(DARYL_CC)
CFLAGS	= $(DARYL_CFLAGS)

LIBNAME = liblinalg
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS	=	BlasAddons.o \
		KrylovMethod.o \
		LinearSolver.o \
		Matrix.o \
		Preconditioner.o 
ifeq ($(HSL),1)
  ifeq ($(PROJ_KRYLOV),1)
OBJS   += ProjectedKrylovMethod.o \
		Projection.o
  endif 
endif 
OBJS   += UmfPackWrapper.o

CINCLUDE=	-I $(UMFPACK_PATH)/Include \
		-I $(AMD_PATH)/Include \
		-I $(UFCONFIG_PATH)/

ifeq ($(HSL),1)
FINCLUDE=       -I ../../dep/HSL/include/ \
                -I ../../global/include/
else
FINCLUDE=       -I ../../global/include/
endif

INCLUDE = ../include/

LIB	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)


BlasAddons.o:./BlasAddons.f90
	 $(F90) -c $(FFLAGS) ./BlasAddons.f90 $(FINCLUDE)

KrylovMethod.o:./KrylovMethod.f90 BlasAddons.o Preconditioner.o
	 $(F90) -c $(FFLAGS) ./KrylovMethod.f90 $(FINCLUDE)
	 
Matrix.o:./Matrix.f90 BlasAddons.o
	 $(F90) -c $(FFLAGS) ./Matrix.f90 $(FINCLUDE)
	 
Preconditioner.o:./Preconditioner.f90 BlasAddons.o
	 $(F90) -c $(FFLAGS) ./Preconditioner.f90 $(FINCLUDE)
	 
ifeq ($(HSL),1)
  ifeq ($(PROJ_KRYLOV),1)
ProjectedKrylovMethod.o:./ProjectedKrylovMethod.f90 BlasAddons.o \
			Projection.o Preconditioner.o
	 $(F90) -c $(FFLAGS) ./ProjectedKrylovMethod.f90 $(FINCLUDE)
	 
Projection.o:./Projection.f90 BlasAddons.o
	 $(F90) -c $(FFLAGS) ./Projection.f90 $(FINCLUDE)
	 
LinearSolver.o:./LinearSolver.f90 KrylovMethod.o Matrix.o \
		ProjectedKrylovMethod.o BlasAddons.o
	 $(F90) -c $(FFLAGS) ./LinearSolver.f90 $(FINCLUDE)
  endif
  else
LinearSolver.o:./LinearSolver.f90 KrylovMethod.o Matrix.o BlasAddons.o
	 $(F90) -c $(FFLAGS) ./LinearSolver.f90 $(FINCLUDE) 
endif
	 
# umf4_f77wrapper.o ./umf4_f77wrapper.c
# 	$(CC) -c $(CFLAGS) ./umf4_f77wrapper.c $(CINCLUDE)

UmfPackWrapper.o: ./UmfPackWrapper.c
	$(CC) -c $(CFLAGS) ./UmfPackWrapper.c $(CINCLUDE)

# This entry allows you to type " make clean " to get rid of
# all object and module files
clean:
	 rm -f -r *.o *.mod *.a

purge: 
	 rm -f -r *.o *.mod *.a $(LIB)/*.a $(INCLUDE)/*.mod
