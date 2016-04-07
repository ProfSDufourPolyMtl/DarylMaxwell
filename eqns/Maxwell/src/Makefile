include ../../../make.inc

F90	= $(DARYL_F90)
FFLAGS	= $(DARYL_F90FLAGS)

CC	= $(DARYL_CC)
CFLAGS	= $(DARYL_CFLAGS)

LIBNAME = libmx3d
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS	=	MX3DDataIO.o \
		MX3DEquations.o \
		MX3DPhysics.o \
		MX3DHistory.o \
		MX3DPreisach.o \
		MX3DResidu.o

FINCLUDE=	-I ../../../global/include/ \
		-I ../../../kernel/include/ \
		-I ../../../linalg/include/ \
		-I ../../../graph/include/ \
		-I ../../../pblms/include/ \
		
INCLUDE = ../include/

LIB	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)

MX3DDataIO.o:./MX3DDataIO.f90
	 $(F90) -c $(FFLAGS) ./MX3DDataIO.f90 $(FINCLUDE)

MX3DEquations.o:./MX3DEquations.f90 MX3DPhysics.o MX3DHistory.o MX3DResidu.o
	 $(F90) -c $(FFLAGS) ./MX3DEquations.f90 $(FINCLUDE)

MX3DPhysics.o:./MX3DPhysics.f90 MX3DHistory.o MX3DPreisach.o
	 $(F90) -c $(FFLAGS) ./MX3DPhysics.f90 $(FINCLUDE)

MX3DHistory.o:./MX3DHistory.f90 MX3DPreisach.o
	 $(F90) -c $(FFLAGS) ./MX3DHistory.f90 $(FINCLUDE)

MX3DPreisach.o:./MX3DPreisach.f90
	 $(F90) -c $(FFLAGS) ./MX3DPreisach.f90 $(FINCLUDE)
 
MX3DResidu.o:./MX3DResidu.f90
	 $(F90) -c $(FFLAGS) ./MX3DResidu.f90 $(FINCLUDE)

clean:
	 rm -f -r *.o *.mod *.a

purge: 
	 rm -f -r *.o *.mod *.a $(LIB)/*.a $(INCLUDE)/*.mod
