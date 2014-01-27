# JEU DE COMPILATEURS POUR DARYL ET HSL SEULEMENT ET FLAGS DE BASE
# GNU
DARYL_F90 = gfortran
DARYL_CC  = gcc

DARYL_F90FLAGS = -cpp -O2 -m64 -ffixed-form
DARYL_CCFLAGS  = -O2 -m64

# INTEL
# DARYL_F90 = ifort
# DARYL_CC  = icc

# DARYL_F90FLAGS = -cpp -O2 -m64 -FI
# DARYL_CCFLAGS  = -O2 -m64

# DEBUGGAGE
# DARYL_F90 = ifort
# DARYL_CC  = icc

# DARYL_F90FLAGS = -cpp -O2 -FI -m64 -assume realloc_lhs -check all -traceback -warn all -fstack-protector -assume protect_parens -implicitnone -nofor-main
# DARYL_CCFLAGS  = -O2 -m64

# EMPLACEMENT DES LIBRAIRIES
# Vous pouvez utiliser le chemin absolu.

ANN_PATH     = $(HOME)/.../Daryl/dep/ann_1.1.2
BLAS_PATH    = $(HOME)/.../Daryl/dep/BLAS
LAPACK_PATH  = $(HOME)/.../Daryl/dep/lapack-3.5.0
UFCONFIG_PATH= $(HOME)/.../Daryl/dep/SuiteSparse/SuiteSparse_config
UMFPACK_PATH = $(HOME)/.../Daryl/dep/SuiteSparse/UMFPACK
AMD_PATH     = $(HOME)/.../Daryl/dep/SuiteSparse/AMD
CHOLMOD_PATH = $(HOME)/.../Daryl/dep/SuiteSparse/CHOLMOD
COLAMD_PATH  = $(HOME)/.../Daryl/dep/SuiteSparse/COLAMD
CCOLAMD_PATH = $(HOME)/.../Daryl/dep/SuiteSparse/CCOLAMD
CAMD_PATH    = $(HOME)/.../Daryl/dep/SuiteSparse/CAMD
METIS_PATH   = $(HOME)/.../Daryl/dep/metis-4.0.3
PARDISO_PATH = $(HOME)/.../Daryl/dep


# Inscrire le nom des lib pour chaque chemin.
ANN_LIB      = -L$(ANN_PATH)/lib/ -lANN
BLAS_LIB     = -L$(BLAS_PATH)/ -lblas
LAPACK_LIB   = -L$(LAPACK_PATH)/ -llapack
UFCONFIG_LIB = -L$(UFCONFIG_PATH)/ -lsuitesparseconfig
UMFPACK_LIB  = -L$(UMFPACK_PATH)/Lib/ -lumfpack
AMD_LIB      = -L$(AMD_PATH)/Lib/ -lamd
CHOLMOD_LIB  = -L$(CHOLMOD_PATH)/Lib/ -lcholmod
COLAMD_LIB   = -L$(COLAMD_PATH)/Lib/ -lcolamd 
CCOLAMD_LIB  = -L$(CCOLAMD_PATH)/Lib/ -lccolamd 
CAMD_LIB     = -L$(CAMD_PATH)/Lib/ -lcamd
METIS_LIB    = -L$(METIS_PATH)/ -lmetis
PARDISO_LIB  = -L$(PARDISO_PATH)/ -lpardiso500-MACOS-X86-64 $(BLAS_LIB) $(LAPACK_LIB) -liomp5
