#include "../../rules.inc"
      module LinearSolverMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use BlasAddonsMod
#ifdef HSL_
      use HSL_ZD11_double, Only : ZD11_type
#endif
      use KrylovMethodMod
#ifdef PROJ_KRYLOV_
      use ProjectedKrylovMethodMod
#endif      
      use MatrixMod

      implicit none 

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
! DEBUT DE L'AIGUILLAGE                                                !
!======================================================================!
      subroutine LinSolve
     &  (
     &  A, P, x, b, aTol, maxTol, LPrecond, LPType, RPrecond, RPType,
     &  Maxfil, solver, pkrylov, krylov, err 
     &  )
      implicit none 
! ARGUMENT(S)
      type(Matrix), intent(inout)                     :: A
      type(Matrix), intent(inout)                     :: P
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(inout)   :: b
      double precision, intent(in)                    :: aTol
      double precision, intent(in)                    :: maxTol
      logical, intent(in)                             :: LPrecond
      character(len=*), intent(in)                    :: LPtype
      logical, intent(in)                             :: RPrecond
      character(len=*), intent(in)                    :: RPtype
      integer, intent(in)                             :: Maxfil
      character(len=*), intent(in)                    :: solver
      logical, intent(in)                             :: pkrylov
      logical, intent(in)                             :: krylov
      integer, intent(out)                            :: err

! LANCEMENT DU SOLVEUR LINEAIRE
#ifdef PROJ_KRYLOV_
! METHODES ITERATIVES PROJETEES
      if(pkrylov) then
         call PKrylovSolve
     &   (
     &   A, P, x, b, aTol, maxTol, LPrecond, LPType, RPrecond, 
     &   RPType, Maxfil, solver, err 
     &   )

! METHODES ITERATIVES STANDARDS
      elseif(krylov) then
#else
      if(krylov)then
#endif
         call KrylovSolve
     &   (
     &   A, x, b, aTol, maxTol, LPrecond, LPType, RPrecond, RPType,
     &   Maxfil, solver, err
     &   )

! ! METHODES DIRECTES
      else
         call DirectSolve(A, x, b, solver, err)
      endif

      return
      end subroutine LinSolve
!======================================================================!
!                                                                      !
!======================================================================!


!----------------- DRIVERS POUR LES SOLVEURS DIRECTS ------------------!


!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DirectSolve(A,x,b,solver, err)
      implicit none 
! ARGUMENT(S)
      type(Matrix), intent(inout)                     :: A
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(inout)   :: b
      character(len=*)                                :: solver
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision, dimension(:), pointer   :: AVal         =>NULL()
      integer, dimension(:), pointer            :: ACol         =>NULL()
      integer, dimension(:), pointer            :: ARow         =>NULL()
      integer                                   :: ARowDim
      integer                                   :: AColDim
      integer                                   :: i 
      double precision, dimension(:), pointer   :: LS          => NULL()
      double precision, dimension(:), pointer   :: RS          => NULL()
      double precision                          :: nrminf      =  0.0d0

! HERE WE GO!
      select case(trim(solver))
#ifdef PARDISO_
      case('PDS')
! CONVERTION LA MATRICE AU BON FORMAT (**CONVERTION DESTRUCTIVE**)
         if(.not. isMatStorage(A,'CRS'))then
            call matConvert(A,'CRS', err)
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, 'DirectSolve')
               return
            endif 
         endif 

! REINITIALISATION DES POINTEURS
         nullify(ACol)
         nullify(ARow)
         nullify(AVal)

! RECCUPERATION DES TABLES DE LA MATRICE ET SA DIMENSION
         call getMatTbl(A, ARow, ACol, AVal, err)
         ARowDim = getRowDim(A)

! ALLOCATION 
         allocate(LS(ARowDim), stat=err)
         if(err==0) allocate(RS(ARowDim), stat=err)
         if(err /= 0)then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'DirectSolve')
            return
         endif
         
! REMISE A L'ECHELLE
         call ComputeRescale(A, LS, RS, err)
         call Rescale(A, LS, RS, err)
         call DXDIVY(ARowDim,b,LS)
         
         nrminf = DNRMINF(ARowDim,b)
         if(nrminf < 1.0d0) nrminf = 1.0d0
         call DSCAL(ARowDim, 1.0d0/nrminf, b, 1)
         
! APPEL DU SOLVEUR
         call PardisoSolve(ARowDim, AVal, ARow, ACol, x, b, err)

         if(err /= OK())then
            err = FAILURE()
            call WriteErrMessage(err, 'DirectSolve')
         else
            err = OK()
         endif 
         
! REMISE A L'ECHELLE
         call DSCAL(ARowDim, nrminf, x, 1)
         call DXDIVY(ARowDim,x,RS)   
         call Unrescale(A, LS, RS, err)
   
! DESALLOCATION
         deallocate(LS)
         deallocate(RS)
         nullify(LS)
         nullify(RS)
#endif
      case('UMF')
! CONVERTION LA MATRICE AU BON FORMAT (**CONVERTION DESTRUCTIVE**)
         if(.not. isMatStorage(A,'CCS'))then
            call matConvert(A,'CCS', err)
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, 'DirectSolve')
               return
            endif 
         endif 

! REINITIALISATION DES POINTEURS
         nullify(ACol)
         nullify(ARow)
         nullify(AVal)
         
! ALLOCATION 
         AColDim = getColDim(A)
         allocate(LS(AColDim), stat=err)
         if(err==0) allocate(RS(AColDim), stat=err)
         if(err /= 0)then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'DirectSolve')
            return
         endif        
         
! REMISE A L'ECHELLE
         call ComputeRescale(A, LS, RS, err)
         call Rescale(A, LS, RS, err)
         call DXDIVY(AColDim,b,LS) 
         
         nrminf = DNRMINF(ARowDim,b)
         if(nrminf < 1.0d0) nrminf = 1.0d0
         call DSCAL(ARowDim, 1.0d0/nrminf, b, 1)

! PASSAGE A L'INDEXATION C
         call shiftMatBase(A,-1)

! RECCUPERATION DES TABLES DE LA MATRICE ET SA DIMENSION
         call getMatTbl(A, ARow, ACol, AVal, err)

! APPEL DU SOLVEUR
         call UmfpackSolve(AColDim, AVal, ARow, ACol, x, b, err)

         if(err /= OK())then
            err = FAILURE()
            call WriteErrMessage(err, 'DirectSolve')
         else
            err = OK()
         endif

! RETOUR A L'INDEXATION FORTRAN
         call shiftMatBase(A,1)
         
! REMISE A L'ECHELLE
         call DSCAL(ARowDim, nrminf, x, 1)
         call DXDIVY(AColDim,x,RS)  
         call Unrescale(A, LS, RS, err)
         
! DESALLOCATION
         deallocate(LS)
         deallocate(RS)
         nullify(LS)
         nullify(RS)

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DirectSolve')
      end select
      
      

      return 
      end subroutine DirectSolve
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine UmfpackSolve
     &  (
     &   AColDim, AVal, ARowInd, AColPtr, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: AColDim
      double precision, dimension(:), intent(in)      :: AVal
      integer, dimension(:), intent(in)               :: ARowInd
      integer, dimension(:), intent(in)               :: AColPtr
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(inout)   :: b
      integer, intent(out)                            :: err

! VARIABLES
      integer*8                                 :: numeric     = 0
      integer*8                                 :: symbolic    = 0
      integer*8                                 :: sys         = 0

      double precision, dimension(20)           :: control     = 0.0d0
      double precision, dimension(90)           :: info        = 0.0d0

! RESOLUTION DU SYSTEME
      call UmfPack_Initialize
     &  (
     &   AColDim, AColDim, AColPtr, ARowInd, AVal, symbolic, 
     &   control, info
     &  )

      if (info (1) /= 0) then
         WRITE(*,*) '1) SORTIE UMFPACK :',INFO(1)
         err = FAILURE()
         call WriteErrMessage(err, 'UmfpackSolve')
         return
      endif

      call UmfPack_Factorize 
     &  (
     &   AColPtr, ARowInd, AVal, symbolic, numeric, control, info
     &  )

      if (info (1) /= 0) then
         WRITE(*,*) '2) SORTIE UMFPACK :',INFO(1)
         err = FAILURE()
         call WriteErrMessage(err, 'UmfpackSolve')
         return
      endif


      sys = 0
      call UmfPack_Solve (sys, x, b, numeric, control, info)

      if (info (1) /= 0) then
         WRITE(*,*) '3) SORTIE UMFPACK :',INFO(1)
         err = FAILURE()
         call WriteErrMessage(err, 'UmfpackSolve')
         return
      endif

      call UmfPack_Finalize (numeric)

      err = OK()
      return
      end subroutine UmfpackSolve
!======================================================================!
!                                                                      !
!======================================================================!
#ifdef PARDISO_MKL_
      subroutine PardisoSolve
     &  (
     &   ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: ARowDim
      double precision, dimension(:), intent(in)      :: AVal
      integer, dimension(:), intent(in)               :: ARowPtr
      integer, dimension(:), intent(in)               :: AColInd
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(inout)   :: b
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: nrhs        = 0
      integer                                   :: maxfct      = 0
      integer                                   :: mnum        = 0
      integer                                   :: mtype       = 0
      integer                                   :: phase       = 0
      integer                                   :: msglvl      = 0
      integer                                   :: idum        = 0

      integer, dimension(64)                    :: iparm       = 0
      integer*8, dimension(64)                  :: pt          = 0

      double precision                          :: ddum        = 0.0d0

! INITIALISATION
      mtype     = 11 ! MATRICE REEl NON-SYMETRIQUE
      call pardisoinit(pt, mtype, iparm)

      msglvl    = 0 
      nrhs      = 1
      maxfct    = 1 
      mnum      = 1

! RESOLUTION DU SYSTEME Mx = b
      phase     = 13  
      iparm(8)  = 1 
      iparm(60) = 0

      call pardiso 
     &  (
     &   pt, maxfct, mnum, mtype, phase, ARowDim, AVal, ARowPtr,
     &   AColInd, idum, nrhs, iparm, msglvl, b, x, err
     &  )

      if( err /= 0) then
         err = FAILURE()
         call WriteErrMessage(err, 'PardisoSolve1')
         return
      endif 

! LIBERATION DE LA MEMOIRE INTERNE DE PARDISO
      phase     = -1
      call pardiso 
     &  (
     &   pt, maxfct, mnum, mtype, phase, ARowDim, ddum, idum, idum,
     &   idum, nrhs, iparm, msglvl, ddum, ddum, err
     &  )

      if( err /= 0) then
         err = FAILURE()
         call WriteErrMessage(err, 'PardisoSolve2')
      else
         err = OK()
      endif 

      return
      end subroutine PardisoSolve
#endif
!======================================================================!
!                                                                      !
!======================================================================!
#ifdef PARDISO_PRJ_
      subroutine PardisoSolve
     &  (
     &   ARowDim, AVal, ARowPtr, AColInd, x, b, err
     &  )
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: ARowDim
      double precision, dimension(:), intent(in)      :: AVal
      integer, dimension(:), intent(in)               :: ARowPtr
      integer, dimension(:), intent(in)               :: AColInd
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(inout)   :: b
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: nrhs        = 0
      integer                                   :: maxfct      = 0
      integer                                   :: mnum        = 0
      integer                                   :: mtype       = 0
      integer                                   :: phase       = 0
      integer                                   :: msglvl      = 0
      integer                                   :: idum        = 0

      integer, dimension(64)                    :: iparm       = 0
      double precision, dimension(64)           :: dparm       = 0.0d0
      integer*8, dimension(64)                  :: pt          = 0

      double precision                          :: ddum        = 0.0d0

! INITIALISATION
      mtype     = 11 ! MATRICE REEl NON-SYMETRIQUE
      call pardisoinit(pt, mtype, 0, iparm, dparm, err)

      iparm(3)  = 1
      msglvl    = 0 
      nrhs      = 1
      maxfct    = 1 
      mnum      = 1

! RESOLUTION DU SYSTEME Mx = b
      phase     = 13  
      iparm(8)  = 1 
      iparm(60) = 0

      
      phase     = 11 
      call pardiso 
     &  (
     &   pt, maxfct, mnum, mtype, phase, ARowDim, AVal, ARowPtr,
     &   AColInd, idum, nrhs, iparm, msglvl, ddum, ddum, err, dparm
     &  )
     
      phase     = 22
      call pardiso 
     &  (
     &   pt, maxfct, mnum, mtype, phase, ARowDim, AVal, ARowPtr,
     &   AColInd, idum, nrhs, iparm, msglvl, ddum, ddum, err, dparm
     &  )
     
      phase     = 33
      call pardiso 
     &  (
     &   pt, maxfct, mnum, mtype, phase, ARowDim, AVal, ARowPtr,
     &   AColInd, idum, nrhs, iparm, msglvl, b, x, err, dparm
     &  )

      if( err /= 0) then
         err = FAILURE()
         call WriteErrMessage(err, 'PardisoSolve1')
         return
      endif 

! LIBERATION DE LA MEMOIRE INTERNE DE PARDISO
      phase     = -1
      call pardiso 
     &  (
     &   pt, maxfct, mnum, mtype, phase, ARowDim, ddum, idum, idum,
     &   idum, nrhs, iparm, msglvl, ddum, ddum, err, dparm
     &  )

      if( err /= 0) then
         err = FAILURE()
         call WriteErrMessage(err, 'PardisoSolve2')
      else
         err = OK()
      endif 

      return
      end subroutine PardisoSolve
#endif
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getNbThreads()
      implicit none
      integer, parameter                         :: charLen     = 10

! VARIABLE(S)
      character(charLen)                         :: chaine      = ''

      integer                                    :: i           = 0
      integer                                    :: n           = 0
      integer                                    :: length      = 0

      CALL getenv("OMP_NUM_THREADS", chaine)

      getNbThreads = 0
      length = len(TRIM(chaine))

      do i = 1, charLen
         n = index('0123456789', chaine(i:i))
         if(n /= 0) then
             getNbThreads = getNbThreads + 10**(length-i)*(n-1)
         endif 
      enddo

      if(getNbThreads == 0) then 
         getNbThreads = 1
      endif 

      return 
      end function getNbThreads
!======================================================================!
!                                                                      !
!======================================================================!


!--------------- DRIVERS POUR LES SOLVEURS ITERATIFS ------------------!


!======================================================================!
!                                                                      !
!======================================================================!
      subroutine KrylovSolve
     &  (
     &   A, x, b, aTol, maxTol, LPrecond, LPType, RPrecond, RPType,
     &   Maxfil, method, err 
     &  )
      implicit none 
! ARGUMENT(S)
      type(Matrix), intent(inout)                     :: A
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(inout)   :: b
      double precision, intent(in)                    :: aTol
      double precision, intent(in)                    :: maxTol
      logical, intent(in)                             :: LPrecond
      character(len=*), intent(in)                    :: LPtype
      logical, intent(in)                             :: RPrecond
      character(len=*), intent(in)                    :: RPtype
      integer, intent(in)                             :: Maxfil
      character(len=*), intent(in)                    :: method
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision, dimension(:), pointer   :: AVal         =>NULL()
      integer, dimension(:), pointer            :: ACol         =>NULL()
      integer, dimension(:), pointer            :: ARow         =>NULL()
      integer                                   :: ARowDim
      type(IterMethData)                        :: IMD
      integer                                   :: i
      double precision, dimension(:), pointer   :: LS          => NULL()
      double precision, dimension(:), pointer   :: RS          => NULL()
      double precision                          :: nrminf      =  0.0d0

! HERE WE GO!
! CONVERTION LA MATRICE AU BON FORMAT (**CONVERTION DESTRUCTIVE**)
      if(.not. isMatStorage(A,'CRS'))then
         call matConvert(A,'CRS', err)
         if(err /= OK())then
            err = FAILURE()
            call WriteErrMessage(err, 'KrylovSolve')
            return
         endif 
      endif 

! REINITIALISATION DES POINTEURS
      nullify(ACol)
      nullify(ARow)
      nullify(AVal)

! RECCUPERATION DES TABLES DE LA MATRICE ET SA DIMENSION
      call getMatTbl(A, ARow, ACol, AVal, err)
      ARowDim = getRowDim(A)
      
! ALLOCATION 
      allocate(LS(ARowDim), stat=err)
      if(err==0) allocate(RS(ARowDim), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DirectSolve')
         return
      endif
         
! ! REMISE A L'ECHELLE
      call ComputeRescale(A, LS, RS, err)
      call Rescale(A, LS, RS, err)
      call DXDIVY(ARowDim,b,LS)
      
      nrminf = DNRMINF(ARowDim,b)
      if(nrminf < 1.0d0) nrminf = 1.0d0
      call DSCAL(ARowDim, 1.0d0/nrminf, b, 1)

! INITIALISATION DES METHODES ITERATIVES ET DES PRECONDITIONNEURS
      call IterMethInitialize
     &  (
     &   IMD, ARowDim, AVal, ARow, ACol, aTol, maxTol, LPrecond,
     &   LPtype, RPrecond, RPType, Maxfil, err
     &  )
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, 'KrylovSolve')
         return
      endif 

! EVALUATION D'UNE SOLUTION INITIALE
!       call INIT_RANDOM_SEED()
!       call RANDOM_NUMBER(x(1:ARowDim))
!       do i=1,ARowDim
!          x(i) = 1.0d-6 - 2.0d-6*x(i)
!       enddo
      call DZEROS(ARowDim, x)
!       call CG_NR(ARowDim, AVal, ARow, ACol, x, b, 25, err)

! RESOLUTION
      call IterMethSolve
     &  (
     &  IMD, ARowDim, AVal, ARow, ACol, x, b, method, err
     &  )
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, 'KrylovSolve')
         return
      endif 

! FINALISATION DES METHODES ITERATIVES ET DES PRECONDITIONNEURS
      call  IterMethFinalize(IMD, err)
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, 'KrylovSolve')
         return
      endif
      
! REMISE A L'ECHELLE
      call DSCAL(ARowDim, nrminf, x, 1)
      call DXDIVY(ARowDim,x,RS)
      call Unrescale(A, LS, RS, err)
      
! DESALLOCATION
      deallocate(LS)
      deallocate(RS)
      nullify(LS)
      nullify(RS)

      err = OK()
      return 
      end subroutine KrylovSolve
!======================================================================!
!                                                                      !
!======================================================================!


!------------ DRIVERS POUR LES SOLVEURS ITERATIFS PROJETES ------------!


!======================================================================!
!                                                                      !
!======================================================================!
#ifdef PROJ_KRYLOV_
      subroutine PKrylovSolve
     & (
     & A, PI, x, b, aTol, maxTol, LPRECOND, LPtype, RPRECOND, RPType, 
     & Maxfil, method, err
     & )
      implicit none 
! ARGUMENT(S)
      type(Matrix), intent(inout)                     :: A
      type(Matrix), intent(inout)                     :: PI
      double precision, dimension(:), intent(inout)   :: x
      double precision, dimension(:), intent(inout)   :: b
      double precision, intent(in)                    :: aTol
      double precision, intent(in)                    :: maxTol
      logical, intent(in)                             :: LPRECOND
      character(len=*), intent(in)                    :: LPtype
      logical, intent(in)                             :: RPRECOND
      character(len=*), intent(in)                    :: RPtype
      integer, intent(in)                             :: Maxfil
      character(len=*), intent(in)                    :: method
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision, dimension(:), pointer   :: AVal         =>NULL()
      integer, dimension(:), pointer            :: ACol         =>NULL()
      integer, dimension(:), pointer            :: ARow         =>NULL()
      integer                                   :: ARowDim
      type(ZD11_type), pointer                  :: P            =>NULL()
      type(ProjIterMethData)                    :: PIMD
      integer                                   :: i 
!       integer                                   :: j
!       double precision                          :: ddum

! HERE WE GO!
! CONVERTION LA MATRICE AU BON FORMAT (**CONVERTION DESTRUCTIVE**)
      if(.not. isMatStorage(A,'CRS'))then
         call matConvert(A,'CRS', err)
         if(err /= OK())then
            err = FAILURE()
            call WriteErrMessage(err, 'PKrylovSolve')
            return
         endif 
      endif 

      if(.not. isMatStorage(PI,'ZD11'))then
         call matConvert(PI,'ZD11', err)
         if(err /= OK())then
            err = FAILURE()
            call WriteErrMessage(err, 'PKrylovSolve')
            return
         endif 
      endif

! REINITIALISATION DES POINTEURS
      nullify(ACol)
      nullify(ARow)
      nullify(AVal)
      nullify(P)

! RECCUPERATION DE LA MATRICE DE PROJECTION
      call GetZD11Mat(PI, P, err)

! RECCUPERATION DES TABLES DE LA MATRICE ET SA DIMENSION
      call getMatTbl(A, ARow, ACol, AVal, err)
      ARowDim = getRowDim(A)

! INITIALISATION DES METHODES ITERATIVES ET DES PRECONDITIONNEURS
      call ProjIterMethInitialize
     &  (
     &   PIMD, P, ARowDim, AVal, ARow, ACol, aTol, maxTol, 
     &   LPRECOND, LPtype, RPRECOND, RPType, Maxfil, err 
     &  )
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, 'PKrylovSolve')
         return
      endif 

! APPROXIMATION INITIALE
!       call INIT_RANDOM_SEED()
!       call RANDOM_NUMBER(x(1:ARowDim))
!       do i=1,ARowDim
!          x(i) = 1.0d-6 - 2.0d-6*x(i)
!       enddo
      call DZEROS(ARowDim, x)
!       call CG_NR(ARowDim, AVal, ARow, ACol, x, b, 25, err)


! RESOLUTION DU SYSTEME Ax = b AVEC LA METHODE CHOISIE
      call ProjIterMethSolve
     &  (
     &   PIMD, ARowDim, AVal, ARow, ACol, x, b, method, err 
     &  )
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, 'PKrylovSolve')
         return
      endif 

! FINALISATION DES METHODES ITERATIVES ET DES PRECONDITIONNEURS
      call ProjIterMethFinalize(PIMD, err)
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, 'PKrylovSolve')
         return
      endif

      err = OK()
      return 
      end subroutine PKrylovSolve    
#endif
!======================================================================!
!                                                                      !
!======================================================================!
      end module LinearSolverMod
