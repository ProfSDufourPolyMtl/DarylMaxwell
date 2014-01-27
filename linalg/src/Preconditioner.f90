      module PreconditionerMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use BlasAddonsMod

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
! PRECONDITIONNEUR AU FORMAT CRS
      type Preconditioner
      private
         character(len=8)                       :: PType        = ''
         integer                                :: rowDim       = 0
         integer, dimension(:), pointer         :: RowPtr       =>NULL()
         integer, dimension(:), pointer         :: DiagPtr      =>NULL()
         integer, dimension(:), pointer         :: ColInd       =>NULL()
         double precision, dimension(:), pointer:: Val          =>NULL()
         
! POUR ILUT
         integer                                :: MAXFIL    = 0

! VECTEUR TEMPORAIRE POUR L'APPLICATION DU PRECONDITIONNEUR
         double precision, dimension(:), pointer:: dTmp         =>NULL()

! VARIABLE POUR LE CONTROLE DE L'INITIALISATION
         logical                                :: INITIALIZED  =.false.
      end type Preconditioner

!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
      private                                   :: newILUO
      private                                   :: ILUOVect
      private                                   :: delILUO
      private                                   :: newMILUP
      private                                   :: MILUPVect
      private                                   :: delMILUP      
      
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  newPrecond
     &  (
     &  P, PType, Maxfil, ARowDim, AVal, ARowPtr, AColInd, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(Preconditioner), intent(inout)                    :: P
      character(len=*), intent(in)                           :: PType
      integer, intent(in)                                    :: Maxfil
      integer, intent(in)                                    :: ARowDim
      double precision, dimension(:), pointer, intent(in)    :: AVal
      integer, dimension(:), pointer, intent(in)             :: ARowPtr
      integer, dimension(:), pointer, intent(in)             :: AColInd
      integer, intent(out)                                   :: err

! VERIFICATION(S)
      if(P%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'newPrecond')
         return
      endif 

      if(ARowDim <= 0)then
         err = EMPTY_ERR()
         call WriteErrMessage(err, 'newPrecond')
         return
      endif 

! INITIALISATION DU PRECONDITIONNEUR 
      P%PType  = trim(PType)
      P%MAXFIL = Maxfil

      select case(trim(PType))
      case('ILUO')
        call newILUO(P, ARowDim, AVal, ARowPtr, AColInd, err)

      case('MILUP')
        call newMILUP(P, Maxfil, ARowDim, AVal, ARowPtr, AColInd, err)

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'newPrecond')
         return
      end select

! ALLOCATION DU VECTEUR TEMPORAIRE
      if(err == OK())then
         allocate(P%dTmp(ARowDim), stat = err)
         if(err /= 0) then
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'newPrecond')
            return
         endif 
      endif

      P%INITIALIZED  = .true.

      return
      end subroutine newPrecond
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  PrecondVect(TN, P, v)
      implicit none 
! ARGUMENT(S)
      character(len=1), intent(in)                    :: TN
      type(Preconditioner), intent(inout)             :: P
      double precision, dimension(:), intent(inout)   :: v

! VERIFICATION(S)
      if(.not. P%INITIALIZED)then
         call WriteErrMessage(FAILURE(), 'PrecondVect')
         stop 
      endif 
      
! AIGUILLAGE VERS LA BONNE FONCTION
      select case(trim(P%PType))
      case('ILUO')
         call ILUOVect(TN, P, v)

      case('MILUP')
         call MILUPVect(TN, P, v)
   
      case default
         call WriteErrMessage(INVALID_ARG_ERR(), 'PrecondVect')
      end select

      return
      end subroutine PrecondVect
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isPrecondInitialize(P)
      implicit none 
! ARGUMENT(S)
      type(Preconditioner), intent(in)          :: P

! LA REPONSE
      isPrecondInitialize = P%INITIALIZED
      return
      end function isPrecondInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  delPrecond(P, err)
      implicit none 
! ARGUMENT(S)
      type(Preconditioner), intent(inout)       :: P
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. P%INITIALIZED) then
         err = OK()
         return
      endif 

! AIGUILLAGE VERS LA BONNE FONCTION DE TERMINAISON
      select case(trim(P%PType))
      case('ILUO')
         call delILUO(P, err)

      case('MILUP')
         call delMILUP(P, err)

      case default
         call WriteErrMessage(INVALID_ARG_ERR(), 'delPrecond')

      end select

      if(associated(P%dtmp))then
         deallocate(P%dtmp)
         nullify(P%dtmp)
      endif

      if(err == OK())then
         P%INITIALIZED = .false.
      endif 

      return
      end subroutine delPrecond
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  newILUO
     &  (
     &   P, ARowDim, AVal, ARowPtr, AColInd, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(Preconditioner), intent(inout)             :: P
      integer, intent(in)                             :: ARowDim
      double precision, dimension(:), intent(in)      :: AVal
      integer, dimension(:), pointer, intent(in)      :: ARowPtr
      integer, dimension(:), pointer, intent(in)      :: AColInd
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: Pnnz
      integer                                   :: i
      integer                                   :: j
      integer                                   :: jj
      integer                                   :: Pijj
      integer                                   :: k
      integer                                   :: kk
      integer                                   :: Diagkk
      double precision, parameter               :: tol   =  1.0d-20
      double precision, parameter               :: mtol  = -1.0d-20
      double precision, parameter               :: pert  =  1.0d-16

      double precision                          :: Pkk
      double precision                          :: Pik
      double precision                          :: Aij
      integer,allocatable,dimension(:)          :: Pi
      

! INITIALISATION
      P%RowPtr => ARowPtr
      P%ColInd => AColInd
      P%rowDim = ARowDim
      Pnnz = ARowPtr(ARowDim+1)-1

! ALLOCATION
      allocate(P%Val(Pnnz), stat = err)
      if(err == 0) allocate(P%DiagPtr(ARowDim), stat = err)
      if(err == 0) allocate(Pi(ARowDim), stat = err)
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'newILUO')
         return
      endif

! INITIALISATION
      call IZEROS(ARowDim, Pi)

! CALCUL DU PRECONDITIONNEUR
! COPIE ET IDENTIFICATION DE L'ELEMENT DIAGONAL
      do j = ARowPtr(1), ARowPtr(2)-1
         P%Val(j) = AVal(j)
      enddo 

! ELEMENT DIAGONAL 
      P%DiagPtr(1) = 1
      Pkk = P%Val(1)
      if(Pkk >= mtol .and. Pkk <= tol) P%Val(1) = sign(pert,Pkk)


      do i = 2,ARowDim
! COPIE ET IDENTIFICATION DE L'ELEMENT DIAGONAL
         do j = ARowPtr(i), ARowPtr(i+1)-1
            jj  = AColInd(j)
            Aij = AVal(j)
            P%Val(j) = Aij
            Pi(jj) = j
         enddo 

! ELEMENT DIAGONAL 
         j = Pi(i)
         P%DiagPtr(i) = j
         Pkk = P%Val(j)
         if(Pkk >= mtol .and. Pkk <= tol) P%Val(j) = sign(pert,Pkk)

! IL N'A PAS D'ELEMENT DIAGONAL
         if(P%DiagPtr(i) == 0) then 
            err = FAILURE()
            deallocate(Pi)
            deallocate(P%DiagPtr)
            deallocate(P%Val)
            nullify(P%DiagPtr)
            nullify(P%Val)
            nullify(P%RowPtr)
            nullify(P%ColInd)
            call WriteErrMessage(err, 'newILUO')
            return
         endif

! FACTORISATION LU PARTIELLE
         do k = P%RowPtr(i), P%DiagPtr(i)-1
            kk     = P%ColInd(k)
            Diagkk = P%DiagPtr(kk)
            Pkk    = P%Val(Diagkk)
            if(Pkk >= mtol .and. Pkk <= tol) Pkk = sign(pert,Pkk)
            P%Val(k) = P%Val(k)/Pkk 
            Pik = P%Val(k)
            if(Pik < mtol .or. Pik > tol)then 
               do j = P%DiagPtr(kk)+1, P%RowPtr(kk+1)-1
                  jj   = P%ColInd(j)
                  Pijj = Pi(jj)
                  if(Pijj /= 0) then 
                     P%Val(Pijj) = P%Val(Pijj) - Pik*P%Val(j)
                  endif
               enddo 
            endif
         enddo 

! REINITIALISATION DE Pi
         Pi(i) = 0
         do j = ARowPtr(i), ARowPtr(i+1)-1
            jj  = AColInd(j)
            Pi(jj) = 0
         enddo         
      enddo

! DESALLOCATION DU TABLEAU TEMPORAIRE
      deallocate(Pi)

      err =  OK()
      return
      end subroutine newILUO
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  ILUOVect(TN, P, v)
! ARGUMENT(S)
      character(len=1), intent(in)                    :: TN
      type(Preconditioner), intent(inout)             :: P
      double precision, dimension(:), intent(inout)   :: v

! APPLICATION DU PRECONDITIONNEUR
      select case(TN)
      case('T')
! ON APPLIQUE LE PRECONDITIONNEUR TRANSPOSE
! ON RESOUD (LU)^T v = v
         call ILUTSolve(P,v)

      case default
! ON RESOUD LU v = v
         call ILUSolve(P,v)
      end select

      return
      end subroutine ILUOVect
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  delILUO(P, err)
      implicit none 
! ARGUMENT(S)
      type(Preconditioner), intent(inout)      :: P
      integer, intent(out)                      :: err

! VERIFICATION(S)
      if(.not. P%INITIALIZED)then
         err = OK()
         return
      endif

! LIBERATION DE LA MEMOIRE ET DESASSOCIATION DES POINTEUR
      if(associated(P%Val))then 
         deallocate(P%Val)
         nullify(P%Val)
      endif 

      if(associated(P%DiagPtr))then 
         deallocate(P%DiagPtr)
         nullify(P%DiagPtr)
      endif 
      
      nullify(P%RowPtr)
      nullify(P%ColInd)
      P%rowDim = 0
      P%PType  = ''

      err = OK()
      return
      end subroutine delILUO
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  newMILUP
     &  (
     &   P, iMaxfil, ARowDim, AVal, ARowPtr, AColInd, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(Preconditioner), intent(inout)             :: P
      integer, intent(in)                             :: iMaxfil
      integer, intent(in)                             :: ARowDim
      double precision, dimension(:), intent(in)      :: AVal
      integer, dimension(:), pointer, intent(in)      :: ARowPtr
      integer, dimension(:), pointer, intent(in)      :: AColInd
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: Pnnz
      integer                                   :: i
      integer                                   :: j
      integer                                   :: jj
      integer                                   :: k
      integer                                   :: kk
      integer                                   :: Diagkk
      integer                                   :: LFill
      integer                                   :: UFill  
      integer                                   :: minPi
      integer                                   :: maxPi   
      integer                                   :: FillIn 
      integer                                   :: MAXFIL
      double precision, parameter               :: tol   =  1.0d-20
      double precision, parameter               :: mtol  = -1.0d-20
      double precision, parameter               :: pert  =  1.0d-16

      double precision                          :: Pkk
      double precision                          :: Pik
      integer,allocatable,dimension(:)          :: Pi
      double precision,allocatable,dimension(:) :: LUi
      double precision                          :: NormAi
      double precision                          :: PikTol
      double precision                          :: mPikTol
      

! INITIALISATION
      Maxfil = iMaxfil
      P%rowDim = ARowDim
      Pnnz = ARowPtr(ARowDim+1)-1
      Pnnz = Pnnz + 2*Maxfil*ARowDim !+ Maxfil*(Maxfil+1)
      if(2*Maxfil >= ARowDim) Pnnz = ARowDim*ARowDim ! DANGER D'OVERFOLW

! ALLOCATION (ON EST COURAGEUX...)
      allocate(P%Val(Pnnz), stat = err)
      if(err == 0) allocate(P%ColInd(Pnnz), stat = err)
      if(err == 0) allocate(P%RowPtr(ARowDim+1), stat = err)
      if(err == 0) allocate(P%DiagPtr(ARowDim), stat = err)
      if(err == 0) allocate(Pi(ARowDim), stat = err)
      if(err == 0) allocate(LUi(ARowDim), stat = err)
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'newMILUP')
         return
      endif

! INITIALISATION
      call IZEROS(ARowDim, Pi)
      call DZEROS(ARowDim, LUi)

! CALCUL DU PRECONDITIONNEUR
      FillIn = 0
      Pnnz = 0
      P%RowPtr(1) = 1

! COPIE ET IDENTIFICATION DE L'ELEMENT DIAGONAL
      do j = ARowPtr(1), ARowPtr(2)-1
         Pnnz           = Pnnz + 1
         P%ColInd(Pnnz) = AColInd(j)
         P%Val(Pnnz)    = AVal(j)
      enddo  
      P%RowPtr(2) = Pnnz + 1

 ! ELEMENT DIAGONAL
      P%DiagPtr(1) = 1
      Pkk = P%Val(1)
      if(Pkk >= mtol .and. Pkk <= tol) P%Val(1) = sign(pert,Pkk)

      MAXFIL = (2*iMAXFIL*ARowDim)/(2*(ARowDim - 1))

      do i = 2,ARowDim         
         NormAi = 0.0d0
! POINTEUR SUR LES ELEMENT DE LA LIGNE i
         do j = ARowPtr(i), ARowPtr(i+1)-1
            jj      = AColInd(j)
            Pi(jj)  = j
            LUi(jj) = Aval(j)
            NormAi  = max(NormAi, abs(Aval(j)))
         enddo 
         PikTol  =  NormAi*1.0d-4
         mPikTol = -NormAi*1.0d-4

! IL N'A PAS D'ELEMENT DIAGONAL
         if(Pi(i) == 0) then 
            err = FAILURE()
            deallocate(Pi)
            deallocate(P%DiagPtr)
            deallocate(P%RowPtr)
            deallocate(P%ColInd)
            deallocate(P%Val)
            nullify(P%DiagPtr)
            nullify(P%Val)
            nullify(P%RowPtr)
            nullify(P%ColInd)
            call WriteErrMessage(err, 'newMILUP')
            return
         endif

! FACTORISATION LU PARTIELLE
         LFill = 0
         UFill = 0
         j =  ARowPtr(i)
         k =  ARowPtr(i+1)-1
         minPi = AColInd(j)
         maxPi = AColInd(k)

         do k = ARowPtr(i), Pi(i)-1
            kk     = AColInd(k)
            Diagkk = P%DiagPtr(kk)
            Pkk    = P%Val(Diagkk)
            if(Pkk >= mtol .and. Pkk <= tol) Pkk = sign(pert,Pkk)
            LUi(kk) = LUi(kk)/Pkk
            Pik     = LUi(kk)

            if(Pik < mPikTol .or. Pik > PikTol)then 
               do j = P%DiagPtr(kk)+1, P%RowPtr(kk+1)-1
                  jj      = P%ColInd(j)
                  LUi(jj) = LUi(jj) - Pik*P%Val(j)
                  if(jj > i) UFill = UFill + 1
                  if(jj < i) LFill = LFill + 1
                  if(LUi(jj) >= mtol .and. LUi(jj) <= tol)then 
                     LUi(jj)=0.0d0
                  else
                     if(jj < minPi) minPi = jj 
                     if(jj > maxPi) maxPi = jj
                  endif
               enddo 
            endif
         enddo 

! ON AJOUTE DES ENTREES
         if(LFill < MAXFIL)then 
            UFill = 2*MAXFIL - LFill
         elseif(UFill < MAXFIL)then
            LFill = 2*MAXFIL - UFill
         else
            LFill = MAXFIL
            UFill = MAXFIL
         endif

         do jj = minPi, maxPi
            if(Pi(jj) > 0)then
               Pnnz           = Pnnz + 1
               P%Val(Pnnz)    = LUi(jj)
               P%ColInd(Pnnz) = jj

               if(jj == i)then 
                  P%DiagPtr(i) = Pnnz
                  Pkk = P%Val(Pnnz)
                  if(Pkk >= mtol .and. Pkk <= tol)then 
                     P%Val(Pnnz) = sign(pert,Pkk)
                  endif 
               endif
               Pi(jj)  = 0
            elseif(jj < i)then
               if(LFill>0 .and. (LUi(jj)<mtol .or. LUi(jj)>tol))then
                  Pnnz           = Pnnz + 1
                  P%Val(Pnnz)    = LUi(jj)
                  P%ColInd(Pnnz) = jj
                  LFill  = LFill - 1
                  FillIn = FillIn + 1
               endif 
            elseif(jj>i)then
               if(UFill>0 .and. (LUi(jj)<mtol .or. LUi(jj)>tol))then
                  Pnnz           = Pnnz + 1
                  P%Val(Pnnz)    = LUi(jj)
                  P%ColInd(Pnnz) = jj
                  UFill  = UFill - 1 
                  FillIn = FillIn + 1
               endif
            endif 
            LUi(jj) = 0.0d0
         enddo
         P%RowPtr(i+1) = Pnnz + 1

         if(i < ARowDim) 
     &   MAXFIL = (2*iMAXFIL*ARowDim - FillIn)/(2*(ARowDim - i))
         MAXFIL = MAX(0, MAXFIL)
         MAXFIL = MIN((ARowDim-1)/2, MAXFIL)
      enddo

! DESALLOCATION DU TABLEAU TEMPORAIRE
      deallocate(Pi)
      deallocate(LUi)

      err =  OK()
      return
      end subroutine newMILUP
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  MILUPVect(TN, P, v)
! ARGUMENT(S)
      character(len=1), intent(in)                    :: TN
      type(Preconditioner), intent(inout)             :: P
      double precision, dimension(:), intent(inout)   :: v

! APPLICATION DU PRECONDITIONNEUR
      select case(TN)
      case('T')
! ON APPLIQUE LE PRECONDITIONNEUR TRANSPOSE
! ON RESOUD (LU)^T v = v
         call ILUTSolve(P,v)

      case default
! ON RESOUD LU v = v
         call ILUSolve(P,v)
      end select

      return
      end subroutine MILUPVect
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  delMILUP(P, err)
      implicit none 
! ARGUMENT(S)
      type(Preconditioner), intent(inout)      :: P
      integer, intent(out)                      :: err

! VERIFICATION(S)
      if(.not. P%INITIALIZED)then
         err = OK()
         return
      endif

! LIBERATION DE LA MEMOIRE ET DESASSOCIATION DES POINTEUR
      deallocate(P%DiagPtr)
      deallocate(P%RowPtr)
      deallocate(P%ColInd)
      deallocate(P%Val)

      nullify(P%DiagPtr)
      nullify(P%Val)
      nullify(P%RowPtr)
      nullify(P%ColInd)

      P%rowDim = 0
      P%PType  = ''

      err = OK()
      return
      end subroutine delMILUP
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ILUSolve(P,v)
      implicit none 
! ARGUMENT(S)
      type(Preconditioner), intent(inout)             :: P  
      double precision, dimension(:), intent(inout)   :: v

! VARIABLES
      integer                                         :: i 
      integer                                         :: j 
      integer                                         :: jj
      double precision                                :: tmp

! DESCENTE TRIANGULAIRE Ly = b
      do i = 2, P%RowDim
         do j = P%RowPtr(i), P%DiagPtr(i)-1
            jj = P%ColInd(j)
            v(i) = v(i) - v(jj)*P%Val(j)
         enddo
      enddo

! MONTEE TRIANGULAIRE Ux = y
      do i = P%RowDim, 1, -1
         j    = P%DiagPtr(i)
         tmp  = 1.0d0/P%Val(j)
         v(i) = v(i)*tmp

         do j = P%DiagPtr(i)+1, P%RowPtr(i+1)-1 
            jj = P%ColInd(j)
            v(i) = v(i) - v(jj)*P%Val(j)*tmp
         enddo
      enddo 

      return
      end subroutine ILUSolve
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ILUTSolve(P,v)
      implicit none 
! ARGUMENT(S)
      type(Preconditioner), intent(inout)             :: P  
      double precision, dimension(:), intent(inout)   :: v

! VARIABLES
      integer                                         :: i 
      integer                                         :: j 
      integer                                         :: jj

! DESCENTE TRIANGULAIRE U^Tx = y
      do i = 1, P%RowDim
         j  = P%DiagPtr(i)
         v(i) = v(i)/P%Val(j)

         do j = P%DiagPtr(i)+1, P%RowPtr(i+1)-1 
            jj = P%ColInd(j)
            v(jj) = v(jj) - v(i)*P%Val(j)
         enddo
      enddo 

! MONTEE TRIANGULAIRE L^Ty = b
      do i = P%RowDim, 2, -1
         do j = P%RowPtr(i), P%DiagPtr(i)-1
            jj = P%ColInd(j)
            v(jj) = v(jj) - v(i)*P%Val(j)
         enddo
      enddo

      return
      end subroutine ILUTSolve
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ILUMult(P,v)
      implicit none 
! ARGUMENT(S)
      type(Preconditioner), intent(inout)             :: P  
      double precision, dimension(:), intent(inout)   :: v

! VARIABLES
      integer                                         :: i 
      integer                                         :: j 
      integer                                         :: jj
      double precision                                :: tmp

! MONTEE TRIANGULAIRE v = Uv 
      do i = 1, P%RowDim
         tmp = 0.0d0
         do j = P%DiagPtr(i), P%RowPtr(i+1) - 1
            jj = P%ColInd(j)
            tmp = tmp + v(jj)*P%Val(j)
         enddo
         v(i) = tmp
      enddo 

! DESCENTE TRIANGULAIRE Ly = v
      do i = 1, P%RowDim
         tmp = 0.0d0
         do j = P%RowPtr(i), P%DiagPtr(i)-1
            jj = P%ColInd(j)
            tmp = tmp + v(jj)*P%Val(j)
         enddo
         v(i) = v(i) + tmp
      enddo

      return
      end subroutine ILUMult
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ILUTMult(P,v)
      implicit none 
! ARGUMENT(S)
      type(Preconditioner), intent(inout)             :: P  
      double precision, dimension(:), intent(inout)   :: v

! VARIABLES
      integer                                         :: i 
      integer                                         :: j 
      integer                                         :: jj

! MONTEE TRIANGULAIRE v = L'v 
      P%dtmp = v
      do i = 1, P%RowDim
         do j = P%RowPtr(i), P%DiagPtr(i)-1
            jj = P%ColInd(j)
            P%dtmp(jj) = P%dtmp(jj) + v(i)*P%Val(j)
         enddo
      enddo 

! DESCENTE TRIANGULAIRE U'y = v
      call DZEROS(P%RowDim,v)
      do i = 1, P%RowDim
         do j = P%DiagPtr(i), P%RowPtr(i+1) - 1
            jj = P%ColInd(j)
            v(jj) = v(jj) + P%dtmp(i)*P%Val(j)
         enddo
      enddo

      return
      end subroutine ILUTMult
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  PrecondMult(TN, P, v)
      implicit none 
! ARGUMENT(S)
      character(len=1), intent(in)                    :: TN
      type(Preconditioner), intent(inout)             :: P
      double precision, dimension(:), intent(inout)   :: v

! VERIFICATION(S)
      if(.not. P%INITIALIZED)then
         call WriteErrMessage(FAILURE(), 'PrecondVect')
         stop 
      endif 
      
! AIGUILLAGE VERS LA BONNE FONCTION
      select case(trim(P%PType))
      case('ILUO')
         select case(TN)
         case('T')
            call ILUTMult(P, v)

         case default
            call ILUMult(P, v)

         end select

      case('MILUP')
         select case(TN)
         case('T')
            call ILUTMult(P, v)

         case default
            call ILUMult(P, v)

         end select
      end select

      return
      end subroutine PrecondMult
!======================================================================!
!                                                                      !
!======================================================================!
      end module PreconditionerMod











