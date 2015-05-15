      module MX3DResiduMod
      use ErrorMod
      use ElementMod
      use QuadratureMod
      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! TABLEAUX DE L'ESPACE DE TRAVAIL I.E. LE "WORKSPACE"                  !
!======================================================================!
      type :: MX3DResiduWorkspace
      private
      double precision, dimension(:), pointer      :: RESIDU    =>NULL()
      double precision, dimension(:,:), pointer    :: VRESIDU   =>NULL()
      double precision, dimension(:,:), pointer    :: DVRESIDU  =>NULL()
      logical :: INITIALIZED = .false.
      end type MX3DResiduWorkspace
      
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MX3DResiduInitialize(RW,err)
      implicit none 
! ARGUMENT
      type(MX3DResiduWorkspace), intent(inout)  :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(RW%INITIALIZED)then 
         err = FAILURE()
         call WriteErrMessage(err,'MX3DResiduInitialize')
         return
      endif
      
! CORPS DE LA FONCTION 
      allocate(RW%RESIDU(MAXNBELDOF),stat=err)
      if(err==0) allocate(RW%VRESIDU(MAXNBELDOF,3),stat=err)
      if(err==0) allocate(RW%DVRESIDU(MAXNBELDOF,MAXQUAD),stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'MX3DResiduInitialize')
         return
      endif

      RW%INITIALIZED = .true.
      err = OK()
      return 
      end subroutine MX3DResiduInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MX3DResiduFinalize(RW,err)
      implicit none 
! ARGUMENT
      type(MX3DResiduWorkspace), intent(inout)  :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(.not. RW%INITIALIZED)then 
         err = OK()
         return
      endif
      
! CORPS DE LA FONCTION 
      deallocate(RW%RESIDU)
      deallocate(RW%VRESIDU)
      deallocate(RW%DVRESIDU)
      
      nullify(RW%RESIDU)
      nullify(RW%VRESIDU)
      nullify(RW%DVRESIDU)

      RW%INITIALIZED = .false.
      err = OK()
      return 
      end subroutine MX3DResiduFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectMassH
     &  (
     &  RW, ED, A, dHdt, PsiH, dHkdt, nbPsiH, Cj, muk, dmuk, nbQuad,
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MX3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: dHdt
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: dHkdt     
      double precision, intent(in)                    :: Cj
      double precision, dimension(:,:,:), intent(in)  :: muk
      double precision, dimension(:,:,:,:)            :: dmuk
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPsiH
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPsiH) =
     &      RW%RESIDU(1:nbPsiH) +
     &      ((muk(1,1,k)*PsiH(n,1,k) + 
     &        muk(1,2,k)*PsiH(n,2,k) + 
     &        muk(1,3,k)*PsiH(n,3,k))*PsiH(1:nbPsiH,1,k)   
     &
     &      +(muk(2,1,k)*PsiH(n,1,k) + 
     &        muk(2,2,k)*PsiH(n,2,k) + 
     &        muk(2,3,k)*PsiH(n,3,k))*PsiH(1:nbPsiH,2,k)     
     &
     &      +(muk(3,1,k)*PsiH(n,1,k) + 
     &        muk(3,2,k)*PsiH(n,2,k) + 
     &        muk(3,3,k)*PsiH(n,3,k))*PsiH(1:nbPsiH,3,k))*weight(k)
         enddo

         RW%RESIDU(1:nbPsiH) = A*RW%RESIDU(1:nbPsiH)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(1:nbPsiH,n) = elMat(1:nbPsiH,n)
     &                        + RW%RESIDU(1:nbPsiH)*Cj
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(1:nbPsiH) = elRHS(1:nbPsiH) - 
     &                     RW%RESIDU(1:nbPsiH)*dHdt(n)
      enddo
      
! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAU
      call VectDMassH
     &  (
     &  RW, ED, A, PsiH, nbPsiH, dHkdt, dmuk, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, err
     &  )

      err = OK()
      return
      end subroutine VectMassH
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectGradMuMass
     &  (
     &  RW, ED, A, H, dHdt, PsiH, Hk, dHkdt, nbPsiH, Cj, gradmuk,
     &  dgradmuk, nbQuad, weight, jac, buildMat, diff, elMat, elRHS, 
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MX3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:), intent(in)      :: dHdt
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:), intent(in)    :: DHkDt      
      double precision, intent(in)                    :: Cj
      double precision, dimension(:,:,:,:)            :: gradmuk
      double precision, dimension(:,:,:,:,:)          :: dgradmuk
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      double precision, dimension(3,3)          :: dmukdt 
      double precision                          :: norm 
      
! VERIFICATION DE DMUK
      norm = MAXVAL(ABS(gradmuk(1:3,1:3,1:3,1:nbQuad)))

      if(norm == 0.0d0)then 
         err = OK()
         return
      endif       

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPsiH
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))

         do k = 1, nbQuad
            dmukdt = gradmuk(1,1:3,1:3,k)*dHkdt(1,k)
     &             + gradmuk(2,1:3,1:3,k)*dHkdt(2,k)
     &             + gradmuk(3,1:3,1:3,k)*dHkdt(3,k)
         
            RW%RESIDU(1:nbPsiH) =
     &      RW%RESIDU(1:nbPsiH) +
     &      ((dmukdt(1,1)*PsiH(n,1,k) + 
     &        dmukdt(1,2)*PsiH(n,2,k) + 
     &        dmukdt(1,3)*PsiH(n,3,k))*PsiH(1:nbPsiH,1,k)   
     &
     &      +(dmukdt(2,1)*PsiH(n,1,k) + 
     &        dmukdt(2,2)*PsiH(n,2,k) + 
     &        dmukdt(2,3)*PsiH(n,3,k))*PsiH(1:nbPsiH,2,k)     
     &
     &      +(dmukdt(3,1)*PsiH(n,1,k) + 
     &        dmukdt(3,2)*PsiH(n,2,k) + 
     &        dmukdt(3,3)*PsiH(n,3,k))*PsiH(1:nbPsiH,3,k))*weight(k)
         enddo 
         RW%RESIDU(1:nbPsiH) = A*RW%RESIDU(1:nbPsiH)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(1:nbPsiH,n) = elMat(1:nbPsiH,n) + RW%RESIDU(1:nbPsiH)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(1:nbPsiH) = elRHS(1:nbPsiH) - RW%RESIDU(1:nbPsiH)*H(n)
      enddo 
      
! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAU
      call VectDGradMuMass
     &  (
     &  RW, ED, A, PsiH, Hk, DHkDt, nbPsiH, Cj, dgradmuk, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, err
     &  )

      err = OK()
      return
      end subroutine VectGradMuMass      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectDMassH
     &  (
     &  RW, ED, A, PsiH, nbPsiH, DHkDt, dmuk, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MX3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: DHkDt
      double precision, dimension(:,:,:,:), intent(in):: dmuk
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0

      double precision                          :: norm

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then
         err = OK()
         return
      endif

! VERIFICATION DE DMUK
      norm = MAXVAL(ABS(dmuk(1:nbPsiH,1:3,1:3,1:nbQuad)))

      if(norm == 0.0d0)then 
         err = OK()
         return
      endif 

! CONSTRUCTION DU TERME ADDITIONNEL POUR LA DERIVEE DU TERME VISQUEUX
      do n = 1, nbPsiH
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH) 
     &                       + ((dmuk(n,1,1,k)*DHkDt(1,k) + 
     &                           dmuk(n,1,2,k)*DHkDt(2,k) + 
     &                           dmuk(n,1,3,k)*DHkDt(3,k))
     &                          *PsiH(1:nbPsiH,1,k)
     &
     &                       +  (dmuk(n,2,1,k)*DHkDt(1,k) + 
     &                           dmuk(n,2,2,k)*DHkDt(2,k) + 
     &                           dmuk(n,2,3,k)*DHkDt(3,k))
     &                          *PsiH(1:nbPsiH,2,k)
     &
     &                       +  (dmuk(n,3,1,k)*DHkDt(1,k) + 
     &                           dmuk(n,3,2,k)*DHkDt(2,k) + 
     &                           dmuk(n,3,3,k)*DHkDt(3,k))
     &                          *PsiH(1:nbPsiH,3,k))*weight(k)
         enddo
         RW%RESIDU(1:nbPsiH) = A*RW%RESIDU(1:nbPsiH)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         elMat(1:nbPsiH,n) = elMat(1:nbPsiH,n) + RW%RESIDU(1:nbPsiH)
      enddo

      err = OK()
      return
      end subroutine VectDMassH
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectDGradMuMass
     &  (
     &  RW, ED, A, PsiH, Hk, DHkDt, nbPsiH, Cj, dgradmuk, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MX3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:), intent(in)    :: DHkDt      
      double precision, intent(in)                    :: Cj
      double precision, dimension(:,:,:,:,:)          :: dgradmuk
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      double precision, dimension(3,3)          :: dmukdt 
      double precision                          :: norm 
      
! VERIFICATION DE DMUK
      norm = MAXVAL(ABS(dgradmuk(1:3,1:nbPsiH,1:3,1:3,1:nbQuad)))

      if(norm == 0.0d0)then 
         err = OK()
         return
      endif       

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPsiH
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))

         do k = 1, nbQuad
            dmukdt = dgradmuk(1,n,1:3,1:3,k)*DHkDt(1,k)
     &             + dgradmuk(2,n,1:3,1:3,k)*DHkDt(2,k)
     &             + dgradmuk(3,n,1:3,1:3,k)*DHkDt(3,k)
         
            RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH) 
     &                       + ((dmukdt(1,1)*Hk(1,k) + 
     &                           dmukdt(1,2)*Hk(2,k) + 
     &                           dmukdt(1,3)*Hk(3,k))
     &                          *PsiH(1:nbPsiH,1,k)
     &
     &                       +  (dmukdt(2,1)*Hk(1,k) + 
     &                           dmukdt(2,2)*Hk(2,k) + 
     &                           dmukdt(2,3)*Hk(3,k))
     &                          *PsiH(1:nbPsiH,2,k)
     &
     &                       +  (dmukdt(3,1)*Hk(1,k) + 
     &                           dmukdt(3,2)*Hk(2,k) + 
     &                           dmukdt(3,3)*Hk(3,k))
     &                          *PsiH(1:nbPsiH,3,k))*weight(k)
         enddo 
         RW%RESIDU(1:nbPsiH) = A*RW%RESIDU(1:nbPsiH)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(1:nbPsiH,n) = elMat(1:nbPsiH,n) + RW%RESIDU(1:nbPsiH)
         endif

      enddo 
      
      err = OK()
      return
      end subroutine VectDGradMuMass    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectRegularizedH
     &  (
     &  RW, ED, H, PsiH, nbPsiH, eps, nbQuad, weight, jac, buildMat, 
     &  diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MX3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      integer, intent(in)                             :: nbPsiH
      double precision, intent(in)                    :: eps
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0

! INITIALISATION
! CONSTRUCTION DU TERME DE STABILILISATION
      do n = 1, nbPsiH
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPsiH) =
     &      RW%RESIDU(1:nbPsiH) +
     &      (PsiH(n,1,k)*PsiH(1:nbPsiH,1,k)
     &      +PsiH(n,2,k)*PsiH(1:nbPsiH,2,k)
     &      +PsiH(n,3,k)*PsiH(1:nbPsiH,3,k))
     &      *weight(k)
         enddo 
         RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)*ABS(jac)*eps

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(1:nbPsiH,n) = elMat(1:nbPsiH,n) + RW%RESIDU(1:nbPsiH)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
!          elRHS(1:nbPsiH) = elRHS(1:nbPsiH) - RW%RESIDU(1:nbPsiH)*H(n)
      enddo 
      
      err = OK()
      return
      end subroutine VectRegularizedH 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectMixedH
     &  (
     &  RW, ED, A, H, PsiH, Hk, nbPsiH, L, GradPhiL, nbPhiL, muk, dmuk, 
     &  nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MX3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      double precision, dimension(:,:), intent(in)    :: Hk
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:), intent(in)      :: L
      double precision, dimension(:,:,:), intent(in)  :: GradPhiL
      integer, intent(in)                             :: nbPhiL
      double precision, dimension(:,:,:), intent(in)  :: muk
      double precision, dimension(:,:,:,:), intent(in):: dmuk
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: m            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: LOffset      = 0
      double precision                          :: norm


! INITIALISATION
      LOffset = getElVarOffset(ED,'L',err)    
      
! ASSERTION : MU EST UN OPERATEUR DE KER(DIV) DANS  KER(DIV)

! INITIALISATION
! CONSTRUCTION DU TERME DE STABILILISATION
      do n = 1, nbPhiL
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))
         do k = 1, nbQuad
            RW%RESIDU(1:nbPsiH) =
     &      RW%RESIDU(1:nbPsiH) +
     &      (GradPhiL(n,1,k)*(muk(1,1,k)*PsiH(1:nbPsiH,1,k) + 
     &                        muk(1,2,k)*PsiH(1:nbPsiH,2,k) + 
     &                        muk(1,3,k)*PsiH(1:nbPsiH,3,k))
     &
     &     + GradPhiL(n,2,k)*(muk(2,1,k)*PsiH(1:nbPsiH,1,k) + 
     &                        muk(2,2,k)*PsiH(1:nbPsiH,2,k) + 
     &                        muk(2,3,k)*PsiH(1:nbPsiH,3,k))
     &
     &     + GradPhiL(n,3,k)*(muk(3,1,k)*PsiH(1:nbPsiH,1,k) + 
     &                        muk(3,2,k)*PsiH(1:nbPsiH,2,k) + 
     &                        muk(3,3,k)*PsiH(1:nbPsiH,3,k)))*weight(k)
         enddo 
!          do k = 1, nbQuad
!             RW%RESIDU(1:nbPsiH) =
!      &      RW%RESIDU(1:nbPsiH) +
!      &      (GradPhiL(n,1,k)*PsiH(1:nbPsiH,1,k)
!      &     + GradPhiL(n,2,k)*PsiH(1:nbPsiH,2,k)
!      &     + GradPhiL(n,3,k)*PsiH(1:nbPsiH,3,k))*weight(k)
!          enddo 
         RW%RESIDU(1:nbPsiH) = A*RW%RESIDU(1:nbPsiH)*ABS(jac)

         
         CINDEX = LOffset + n
         FINDEX = 1
         LINDEX = nbPsiH

         if(buildMat) then
            elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX)
     &                                  + RW%RESIDU(1:nbPsiH)
! SYMETRIE
            elMat(CINDEX,FINDEX:LINDEX) = elMat(CINDEX,FINDEX:LINDEX) 
     &                                  + RW%RESIDU(1:nbPsiH)
         endif 

         elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                        - RW%RESIDU(1:nbPsiH)*L(n)
! SYMETRIE
         do m = 1, nbPsiH
            elRHS(CINDEX) = elRHS(CINDEX) - RW%RESIDU(m)*H(m)
         enddo
      enddo 
      
! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAU
      call VectDMixedH
     &  (
     &  RW, ED, A, Hk, nbPsiH, L, GradPhiL, nbPhiL, dmuk, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, err
     &  )
      
      err = OK()
      return
      end subroutine VectMixedH 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectDMixedH
     &  (
     &  RW, ED, A, Hk, nbPsiH, L, GradPhiL, nbPhiL, dmuk, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MX3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:,:), intent(in)    :: Hk
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:), intent(in)      :: L
      double precision, dimension(:,:,:), intent(in)  :: GradPhiL
      integer, intent(in)                             :: nbPhiL
      double precision, dimension(:,:,:,:), intent(in):: dmuk
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: m            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: LOffset      = 0
      double precision                          :: norm

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then
         err = OK()
         return
      endif

! VERIFICATION DE DMUK
      norm = MAXVAL(ABS(dmuk(1:nbPsiH,1:3,1:3,1:nbQuad)))

      if(norm == 0.0d0)then 
         err = OK()
         return
      endif 
      
! INITIALISATION
      LOffset = getElVarOffset(ED,'L',err)      

! INITIALISATION
! CONSTRUCTION DU TERME DE STABILILISATION
      do n = 1, nbPhiL
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPsiH) =
     &      RW%RESIDU(1:nbPsiH) +
     &      (GradPhiL(n,1,k)*(dmuk(1:nbPsiH,1,1,k)*Hk(1,k) + 
     &                        dmuk(1:nbPsiH,1,2,k)*Hk(2,k) + 
     &                        dmuk(1:nbPsiH,1,3,k)*Hk(3,k))
     &
     &     + GradPhiL(n,2,k)*(dmuk(1:nbPsiH,2,1,k)*Hk(1,k) + 
     &                        dmuk(1:nbPsiH,2,2,k)*Hk(2,k) + 
     &                        dmuk(1:nbPsiH,2,3,k)*Hk(3,k))
     &
     &     + GradPhiL(n,3,k)*(dmuk(1:nbPsiH,3,1,k)*Hk(1,k) + 
     &                        dmuk(1:nbPsiH,3,2,k)*Hk(2,k) + 
     &                        dmuk(1:nbPsiH,3,3,k)*Hk(3,k)))*weight(k)
         enddo 
         RW%RESIDU(1:nbPsiH) = A*RW%RESIDU(1:nbPsiH)*ABS(jac)

         
         CINDEX = LOffset + n
         FINDEX = 1
         LINDEX = nbPsiH

         elMat(CINDEX,FINDEX:LINDEX) = elMat(CINDEX,FINDEX:LINDEX) 
     &                               + RW%RESIDU(1:nbPsiH)
      enddo 
      
      err = OK()
      return
      end subroutine VectDMixedH 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectCurlCurlH
     &  (
     &  RW, ED, A, H, CurlPsiH, CurlHk, nbPsiH, rhok, drhok, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MX3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:,:,:), intent(in)  :: CurlPsiH
      double precision, dimension(:,:), intent(in)    :: CurlHk 
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:,:), intent(in)  :: rhok
      double precision, dimension(:,:,:,:), intent(in):: drhok
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPsiH
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPsiH) =
     &      RW%RESIDU(1:nbPsiH) +
     &      ((rhok(1,1,k)*CurlPsiH(n,1,k) +
     &        rhok(1,2,k)*CurlPsiH(n,2,k) +
     &        rhok(1,3,k)*CurlPsiH(n,3,k))*CurlPsiH(1:nbPsiH,1,k) 
     &
     &      +(rhok(2,1,k)*CurlPsiH(n,1,k) +
     &        rhok(2,2,k)*CurlPsiH(n,2,k) +
     &        rhok(2,3,k)*CurlPsiH(n,3,k))*CurlPsiH(1:nbPsiH,2,k) 
     &
     &      +(rhok(3,1,k)*CurlPsiH(n,1,k) +
     &        rhok(3,2,k)*CurlPsiH(n,2,k) +
     &        rhok(3,3,k)*CurlPsiH(n,3,k))*CurlPsiH(1:nbPsiH,3,k))
     &      *weight(k)
         enddo 
         RW%RESIDU(1:nbPsiH) = A*RW%RESIDU(1:nbPsiH)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(1:nbPsiH,n) = elMat(1:nbPsiH,n) + RW%RESIDU(1:nbPsiH)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(1:nbPsiH) = elRHS(1:nbPsiH) - RW%RESIDU(1:nbPsiH)*H(n)
      enddo 
      
! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAU
      call VectDCurlCurlH
     &  (
     &  RW, ED, A, CurlPsiH, CurlHk, nbPsiH, drhok, nbQuad, weight, 
     &  jac, buildMat, diff, elMat, elRHS, err
     &  )

      err = OK()
      return
      end subroutine VectCurlCurlH
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectDCurlCurlH
     &  (
     &  RW, ED, A, CurlPsiH, CurlHk, nbPsiH, drhok, nbQuad, weight, 
     &  jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MX3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:,:,:), intent(in)  :: CurlPsiH
      double precision, dimension(:,:), intent(in)    :: CurlHk  
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:,:,:), intent(in):: drhok
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0

      double precision                          :: norm

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then
         err = OK()
         return
      endif

! VERIFICATION DE DMUK
      norm = MAXVAL(ABS(drhok(1:nbPsiH,1:3,1:3,1:nbQuad)))
      
      if(norm == 0.0d0)then 
         err = OK()
         return
      endif 

! CONSTRUCTION DU TERME ADDITIONNEL POUR LA DERIVEE DU TERME VISQUEUX
      do n = 1, nbPsiH
         call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPsiH) =
     &      RW%RESIDU(1:nbPsiH) +
     &      ((drhok(n,1,1,k)*CurlHk(1,k) +
     &        drhok(n,1,2,k)*CurlHk(2,k) +
     &        drhok(n,1,3,k)*CurlHk(3,k))*CurlPsiH(1:nbPsiH,1,k) 
     &
     &      +(drhok(n,2,1,k)*CurlHk(1,k) +
     &        drhok(n,2,2,k)*CurlHk(2,k) +
     &        drhok(n,2,3,k)*CurlHk(3,k))*CurlPsiH(1:nbPsiH,2,k) 
     &
     &      +(drhok(n,3,1,k)*CurlHk(1,k) +
     &        drhok(n,3,2,k)*CurlHk(2,k) +
     &        drhok(n,3,3,k)*CurlHk(3,k))*CurlPsiH(1:nbPsiH,3,k))
     &      *weight(k)
         enddo 
         RW%RESIDU(1:nbPsiH) = A*RW%RESIDU(1:nbPsiH)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         elMat(1:nbPsiH,n) = elMat(1:nbPsiH,n) + RW%RESIDU(1:nbPsiH)
      enddo

      err = OK()
      return
      end subroutine VectDCurlCurlH  
!======================================================================!
!                                                                      !
!======================================================================!
      end module MX3DResiduMod
      
      
! UNUSED
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine NodalMixedH
!      &  (
!      &  ED, H, PhiH, Hk, nbPhiH, L, GradPhiL, nbPhiL, muk, dmuk, nbQuad, 
!      &  weight, jac, buildMat, diff, elMat, elRHS, err
!      &  )
!       implicit none 
! ! ARGUMENT(S)
!       type(ElementData), intent(in)                   :: ED
!       double precision, dimension(:), intent(in)      :: H
!       double precision, dimension(:,:), intent(in)    :: PhiH
!       double precision, dimension(:,:), intent(in)    :: Hk
!       integer, intent(in)                             :: nbPhiH
!       double precision, dimension(:), intent(in)      :: L
!       double precision, dimension(:,:,:), intent(in)  :: GradPhiL
!       integer, intent(in)                             :: nbPhiL
!       double precision, dimension(:,:,:), intent(in)  :: muk
!       double precision, dimension(:,:,:,:), intent(in):: dmuk
!       integer, intent(in)                             :: nbQuad
!       double precision, dimension(:), intent(in)      :: weight
!       double precision, intent(in)                    :: jac
!       logical, intent(in)                             :: buildMat
!       logical, intent(in)                             :: diff
!       double precision, dimension(:,:), intent(inout) :: elMat
!       double precision, dimension(:), intent(inout)   :: elRHS
!       integer, intent(out)                            :: err 
! 
! ! VARIABLE(S)
!       integer                                   :: i            = 0
!       integer                                   :: k            = 0
!       integer                                   :: m            = 0
!       integer                                   :: n            = 0
!       integer                                   :: FINDEX       = 0
!       integer                                   :: LINDEX       = 0
!       integer                                   :: CINDEX       = 0
!       integer                                   :: LOffset      = 0
!       
! ! INITIALISATION
!       LOffset = getElVarOffset(ED,'L',err)
! 
! ! CALCUL DU RW%RESIDU DE PRESSION ET DE CONTINUITE
!       do m = 1, nbPhiL
!          call DZEROS(3*nbPhiH, RW%RESIDU(1:3*nbPhiH))         
! ! INTEGRATION
!          do i = 1, 3
!             FINDEX = (i-1)*nbPhiH + 1
!             LINDEX = (i-1)*nbPhiH + nbPhiH
!             do k = 1, nbQuad
!                RW%RESIDU(FINDEX:LINDEX) =  RW%RESIDU(FINDEX:LINDEX)  +
!      &         (muk(1,i,k)*GradPhiL(m,1,k) +
!      &          muk(2,i,k)*GradPhiL(mj,2,k) +
!      &          muk(3,i,k)*GradPhiL(m,3,k))*PhiH(1:nbPhiH,k)*weight(k)
!             enddo 
!          enddo          
!          RW%RESIDU(1:3*nbPhiH) = RW%RESIDU(1:3*nbPhiH)*ABS(jac)
! 
!          CINDEX = LOffset + m
!          FINDEX = 1
!          LINDEX = 3*nbPhiH
! 
!          if(buildMat) then
!             elMat(CINDEX,FINDEX:LINDEX) = elMat(CINDEX,FINDEX:LINDEX) 
!      &                                  + RW%RESIDU(1:3*nbPhiH)
!          endif 
! 
!          do n = 1, 3*nbPhiH
!             elRHS(CINDEX) = elRHS(CINDEX) - RW%RESIDU(n)*H(n)
!          enddo
!          
!          
!          call DZEROS(3*nbPhiH, RW%RESIDU(1:3*nbPhiH))         
! ! INTEGRATION
!          do i = 1, 3
!             FINDEX = (i-1)*nbPhiH + 1
!             LINDEX = (i-1)*nbPhiH + nbPhiH
!             do k = 1, nbQuad
!                RW%RESIDU(FINDEX:LINDEX) =  RW%RESIDU(FINDEX:LINDEX)  +
!      &         GradPhiL(m,i,k)*PhiH(1:nbPhiH,k)*weight(k)
!             enddo 
!          enddo          
!          RW%RESIDU(1:3*nbPhiH) = RW%RESIDU(1:3*nbPhiH)*ABS(jac)
! 
!          CINDEX = LOffset + m
!          FINDEX = 1
!          LINDEX = 3*nbPhiH
! 
!          if(buildMat) then
!             elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX)
!      &                                  + RW%RESIDU(1:3*nbPhiH)
!          endif 
! 
!          elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
!      &                        - RW%RESIDU(1:3*nbPhiH)*L(m)
!       enddo
!       
! ! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAU
! !       call NodalDMixedH
! !      &  (
! !      &  ED, Hk, PhiH, nbPhiH, L, GradPhiL, nbPhiL, dmuk, nbQuad, 
! !      &  weight, jac, buildMat, diff, elMat, elRHS, err
! !      &  )
! 
!       err = OK()
!       return
!       end subroutine NodalMixedH  
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine VectMixedH
!      &  (
!      &  ED, H, PsiH, Hk, nbPsiH, L, GradPhiL, nbPhiL, muk, dmuk, nbQuad, 
!      &  weight, jac, buildMat, diff, elMat, elRHS, err
!      &  )
!       implicit none 
! ! ARGUMENT(S)
!       type(ElementData), intent(in)                   :: ED
!       double precision, dimension(:), intent(in)      :: H
!       double precision, dimension(:,:,:), intent(in)  :: PsiH
!       double precision, dimension(:,:), intent(in)    :: Hk
!       integer, intent(in)                             :: nbPsiH
!       double precision, dimension(:), intent(in)      :: L
!       double precision, dimension(:,:,:), intent(in)  :: GradPhiL
!       integer, intent(in)                             :: nbPhiL
!       double precision, dimension(:,:,:), intent(in)  :: muk
!       double precision, dimension(:,:,:,:), intent(in):: dmuk
!       integer, intent(in)                             :: nbQuad
!       double precision, dimension(:), intent(in)      :: weight
!       double precision, intent(in)                    :: jac
!       logical, intent(in)                             :: buildMat
!       logical, intent(in)                             :: diff
!       double precision, dimension(:,:), intent(inout) :: elMat
!       double precision, dimension(:), intent(inout)   :: elRHS
!       integer, intent(out)                            :: err 
! 
! ! VARIABLE(S)
!       integer                                   :: m            = 0
!       integer                                   :: k            = 0
!       integer                                   :: n            = 0
!       integer                                   :: FINDEX       = 0
!       integer                                   :: LINDEX       = 0
!       integer                                   :: CINDEX       = 0
!       integer                                   :: LOffset      = 0
!       double precision                          :: norm
! 
! 
! ! INITIALISATION
!       LOffset = getElVarOffset(ED,'L',err)      
! 
! ! INITIALISATION
! ! CONSTRUCTION DU TERME DE STABILILISATION
!       do n = 1, nbPhiL
!          call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))
!          do k = 1, nbQuad
!             RW%RESIDU(1:nbPsiH) =
!      &      RW%RESIDU(1:nbPsiH) +
!      &      (GradPhiL(n,1,k)*(muk(1,1,k)*PsiH(1:nbPsiH,1,k) + 
!      &                        muk(1,2,k)*PsiH(1:nbPsiH,2,k) + 
!      &                        muk(1,3,k)*PsiH(1:nbPsiH,3,k))
!      &
!      &     + GradPhiL(n,2,k)*(muk(2,1,k)*PsiH(1:nbPsiH,1,k) + 
!      &                        muk(2,2,k)*PsiH(1:nbPsiH,2,k) + 
!      &                        muk(2,3,k)*PsiH(1:nbPsiH,3,k))
!      &
!      &     + GradPhiL(n,3,k)*(muk(3,1,k)*PsiH(1:nbPsiH,1,k) + 
!      &                        muk(3,2,k)*PsiH(1:nbPsiH,2,k) + 
!      &                        muk(3,3,k)*PsiH(1:nbPsiH,3,k)))*weight(k)
!          enddo 
!          RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)*ABS(jac)
! 
!          
!          CINDEX = LOffset + n
!          FINDEX = 1
!          LINDEX = nbPsiH
! 
!          if(buildMat) then
!             elMat(CINDEX,FINDEX:LINDEX) = elMat(CINDEX,FINDEX:LINDEX) 
!      &                                  + RW%RESIDU(1:nbPsiH)
!          endif 
! 
!          do m = 1, nbPsiH
!             elRHS(CINDEX) = elRHS(CINDEX) - RW%RESIDU(m)*H(m)
!          enddo                 
!          
!          call DZEROS(nbPsiH, RW%RESIDU(1:nbPsiH))
!          do k = 1, nbQuad
!             RW%RESIDU(1:nbPsiH) =
!      &      RW%RESIDU(1:nbPsiH) +
!      &      (GradPhiL(n,1,k)*PsiH(1:nbPsiH,1,k)
!      &     + GradPhiL(n,2,k)*PsiH(1:nbPsiH,2,k)
!      &     + GradPhiL(n,3,k)*PsiH(1:nbPsiH,3,k))*weight(k)
!          enddo 
!          RW%RESIDU(1:nbPsiH) = RW%RESIDU(1:nbPsiH)*ABS(jac)
! 
!          
!          CINDEX = LOffset + n
!          FINDEX = 1
!          LINDEX = nbPsiH
! 
!          if(buildMat) then
!             elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX)
!      &                                  + RW%RESIDU(1:nbPsiH)
!          endif 
! 
!          elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
!      &                        - RW%RESIDU(1:nbPsiH)*L(n)
!       enddo 
!       
! ! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAU
! !       call VectDMixedH
! !      &  (
! !      &  ED, Hk, nbPsiH, L, GradPhiL, nbPhiL, dmuk, nbQuad, weight, 
! !      &  jac, buildMat, diff, elMat, elRHS, err
! !      &  )
!       
!       err = OK()
!       return
!       end subroutine VectMixedH 

!======================================================================!
!                                                                      !
!======================================================================!
!       subroutine NodalMassH
!      &  (
!      &  RW, ED, dHdt, PhiH, DHkDt, nbPhiH, Cj, muk, dmuk, nbQuad, 
!      &  weight, jac, buildMat, diff, elMat, elRHS, err
!      &  )
!       implicit none 
! ! ARGUMENT(S)
!       type(MX3DResiduWorkspace), intent(inout)        :: RW
!       type(ElementData), intent(in)                   :: ED
!       double precision, dimension(:), intent(in)      :: dHdt
!       double precision, dimension(:,:), intent(in)    :: PhiH
!       double precision, dimension(:,:), intent(in)    :: DHkDt
!       integer, intent(in)                             :: nbPhiH
!       double precision, intent(in)                    :: Cj
!       double precision, dimension(:,:,:), intent(in)  :: muk
!       double precision, dimension(:,:,:,:), intent(in):: dmuk
!       integer, intent(in)                             :: nbQuad
!       double precision, dimension(:), intent(in)      :: weight
!       double precision, intent(in)                    :: jac
!       logical, intent(in)                             :: buildMat
!       logical, intent(in)                             :: diff
!       double precision, dimension(:,:), intent(inout) :: elMat
!       double precision, dimension(:), intent(inout)   :: elRHS
!       integer, intent(out)                            :: err 
! 
! ! VARIABLE(S)
!       integer                                   :: i            = 0
!       integer                                   :: j            = 0
!       integer                                   :: k            = 0
!       integer                                   :: n            = 0
!       integer                                   :: FINDEX       = 0
!       integer                                   :: LINDEX       = 0
!       integer                                   :: CINDEX       = 0
! 
! ! CONSTRUCTION DU TERME DE MASSE
!       do n = 1, nbPhiH
!          call DZEROS(3*nbPhiH, RW%VRESIDU(1:3*nbPhiH,1))
!          call DZEROS(3*nbPhiH, RW%VRESIDU(1:3*nbPhiH,2))
!          call DZEROS(3*nbPhiH, RW%VRESIDU(1:3*nbPhiH,3))
! 
!          
!          do j = 1, 3
!             do i = 1, 3
!                FINDEX = (i-1)*nbPhiH + 1
!                LINDEX = (i-1)*nbPhiH + nbPhiH
!                do k = 1, nbQuad
!                   RW%VRESIDU(FINDEX:LINDEX,j) = 
!      &            RW%VRESIDU(FINDEX:LINDEX,j) +
!      &            muk(i,j,k)*PhiH(n,k)*PhiH(1:nbPhiH,k)*weight(k)
!                enddo
!             enddo 
!          enddo 
!          RW%VRESIDU(1:3*nbPhiH,1:3)=RW%VRESIDU(1:3*nbPhiH,1:3)*ABS(jac)
! 
! ! AJOUT AU SYSTEM ELEMENTAIRE
!          FINDEX = 1
!          LINDEX = 3*nbPhiH
! 
!          do i = 1, 3
!             CINDEX = (i-1)*nbPhiH + n
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             if(buildMat)then
!                elMat(FINDEX:LINDEX,CINDEX) = 
!      &         elMat(FINDEX:LINDEX,CINDEX) +
!      &         RW%VRESIDU(FINDEX:LINDEX,i)*Cj
!             endif
! 
! ! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
!             elRHS(FINDEX:LINDEX) = 
!      &      elRHS(FINDEX:LINDEX) - 
!      &      RW%VRESIDU(FINDEX:LINDEX,i)*dHdt(CINDEX)
!          enddo
!       enddo 
! 
! ! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAU
!       call NodalDMassH
!      &  (
!      &  RW, ED, PhiH, nbPhiH, DHkDt, dmuk, nbQuad, weight, jac, 
!      &  buildMat, diff, elMat, err
!      &  )
!      
!       err = OK()
!       return
!       end subroutine NodalMassH
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine NodalDMassH
!      &  (
!      &  RW, ED, PhiH, nbPhiH, DHkDt, dmuk, nbQuad, weight, jac, 
!      &  buildMat, diff, elMat, err
!      &  )
!       implicit none 
! ! ARGUMENT(S)
!       type(MX3DResiduWorkspace), intent(inout)        :: RW
!       type(ElementData), intent(in)                   :: ED
!       double precision, dimension(:,:), intent(in)    :: PhiH
!       integer, intent(in)                             :: nbPhiH
!       double precision, dimension(:,:), intent(in)    :: DHkDt
!       double precision, dimension(:,:,:,:), intent(in):: dmuk
!       integer, intent(in)                             :: nbQuad
!       double precision, dimension(:), intent(in)      :: weight
!       double precision, intent(in)                    :: jac
!       logical, intent(in)                             :: buildMat
!       logical, intent(in)                             :: diff
!       double precision, dimension(:,:), intent(inout) :: elMat
!       integer, intent(out)                            :: err 
! 
! ! VARIABLE(S)
!       integer                                   :: i            = 0
!       integer                                   :: j            = 0
!       integer                                   :: k            = 0
!       integer                                   :: n            = 0
!       integer                                   :: FINDEX       = 0
!       integer                                   :: LINDEX       = 0
!       integer                                   :: CINDEX       = 0
!       double precision                          :: norm         = 0.0d0
! 
! ! VERIFICATION
!       if((.not. buildMat) .or. (.not. diff))then
!          err = OK()
!          return
!       endif
! 
! ! VERIFICATION DE DMUK
!       norm = MAXVAL(ABS(dmuk(1:3*nbPhiH,1:3,1:3,1:nbQuad)))
!       
! ! CONSTRUCTION DU TERME DE MASSE
!       do n = 1, nbPhiH
!          call DZEROS(3*nbPhiH, RW%VRESIDU(1:3*nbPhiH,1))
!          call DZEROS(3*nbPhiH, RW%VRESIDU(1:3*nbPhiH,2))
!          call DZEROS(3*nbPhiH, RW%VRESIDU(1:3*nbPhiH,3))
!        
!          do j = 1, 3
!             do i = 1, 3
!                CINDEX = (i-1)*nbPhiH + n
!                FINDEX = (i-1)*nbPhiH + 1
!                LINDEX = (i-1)*nbPhiH + nbPhiH
!                
!                do k = 1, nbQuad
!                   RW%VRESIDU(FINDEX:LINDEX,j) = 
!      &            RW%VRESIDU(FINDEX:LINDEX,j) +
!      &            dmuk(CINDEX,i,j,k)*DHkDt(j,k)*
!      &            PhiH(1:nbPhiH,k)*weight(k)
!                enddo
!             enddo 
!          enddo 
!          RW%RESIDU(1:3*nbPhiH)=RW%RESIDU(1:3*nbPhiH)*ABS(jac)
! 
! 
! ! AJOUT A LA MATRICE ELEMENTAIRE
!          FINDEX = 1
!          LINDEX = 3*nbPhiH
! 
!          do i = 1, 3
!             CINDEX = (i-1)*nbPhiH + n
!             if(buildMat)then
!                elMat(FINDEX:LINDEX,CINDEX) = 
!      &         elMat(FINDEX:LINDEX,CINDEX) +
!      &         RW%VRESIDU(FINDEX:LINDEX,i)
!             endif
!          enddo
!       enddo 
!      
!       err = OK()
!       return
!       end subroutine NodalDMassH     
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine NodalMixedH
!      &  (
!      &  RW, ED, H, PhiH, Hk, nbPhiH, L, GradPhiL, nbPhiL, muk, dmuk, 
!      &  nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
!      &  )
!       implicit none 
! ! ARGUMENT(S)
!       type(MX3DResiduWorkspace), intent(inout)        :: RW
!       type(ElementData), intent(in)                   :: ED
!       double precision, dimension(:), intent(in)      :: H
!       double precision, dimension(:,:), intent(in)    :: PhiH
!       double precision, dimension(:,:), intent(in)    :: Hk
!       integer, intent(in)                             :: nbPhiH
!       double precision, dimension(:), intent(in)      :: L
!       double precision, dimension(:,:,:), intent(in)  :: GradPhiL
!       integer, intent(in)                             :: nbPhiL
!       double precision, dimension(:,:,:), intent(in)  :: muk
!       double precision, dimension(:,:,:,:), intent(in):: dmuk
!       integer, intent(in)                             :: nbQuad
!       double precision, dimension(:), intent(in)      :: weight
!       double precision, intent(in)                    :: jac
!       logical, intent(in)                             :: buildMat
!       logical, intent(in)                             :: diff
!       double precision, dimension(:,:), intent(inout) :: elMat
!       double precision, dimension(:), intent(inout)   :: elRHS
!       integer, intent(out)                            :: err 
! 
! ! VARIABLE(S)
!       integer                                   :: i            = 0
!       integer                                   :: k            = 0
!       integer                                   :: m            = 0
!       integer                                   :: n            = 0
!       integer                                   :: FINDEX       = 0
!       integer                                   :: LINDEX       = 0
!       integer                                   :: CINDEX       = 0
!       integer                                   :: LOffset      = 0
!       
! ! INITIALISATION
!       LOffset = getElVarOffset(ED,'L',err)
!       
! ! ASSERTION : MU EST UN OPERATEUR DE KER(GRAD) DANS  KER(GRAD)
! 
! ! CALCUL DU RW%RESIDU DE PRESSION ET DE CONTINUITE
!       do m = 1, nbPhiL
!          call DZEROS(3*nbPhiH, RW%RESIDU(1:3*nbPhiH))         
! ! INTEGRATION
!          do i = 1, 3
!             FINDEX = (i-1)*nbPhiH + 1
!             LINDEX = (i-1)*nbPhiH + nbPhiH
!             do k = 1, nbQuad
!                RW%RESIDU(FINDEX:LINDEX) =  RW%RESIDU(FINDEX:LINDEX)  +
!      &         (muk(1,i,k)*GradPhiL(m,1,k) +
!      &          muk(2,i,k)*GradPhiL(m,2,k) +
!      &          muk(3,i,k)*GradPhiL(m,3,k))*PhiH(1:nbPhiH,k)*weight(k)
!             enddo 
! !             do k = 1, nbQuad
! !                RW%RESIDU(FINDEX:LINDEX) =  RW%RESIDU(FINDEX:LINDEX)  +
! !      &         GradPhiL(m,i,k)*PhiH(1:nbPhiH,k)*weight(k)
! !             enddo 
!          enddo          
!          RW%RESIDU(1:3*nbPhiH) = RW%RESIDU(1:3*nbPhiH)*ABS(jac)
! 
!          CINDEX = LOffset + m
!          FINDEX = 1
!          LINDEX = 3*nbPhiH
! 
!          if(buildMat) then
!             elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX)
!      &                                  + RW%RESIDU(1:3*nbPhiH)
! ! SYMETRIE
!             elMat(CINDEX,FINDEX:LINDEX) = elMat(CINDEX,FINDEX:LINDEX) 
!      &                                  + RW%RESIDU(1:3*nbPhiH)
!          endif 
! 
!          elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
!      &                        - RW%RESIDU(1:3*nbPhiH)*L(m)
! ! SYMETRIE
!          do n = 1, 3*nbPhiH
!             elRHS(CINDEX) = elRHS(CINDEX) - RW%RESIDU(n)*H(n)
!          enddo
!       enddo
!       
! ! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAU
!       call NodalDMixedH
!      &  (
!      &  RW, ED, Hk, PhiH, nbPhiH, L, GradPhiL, nbPhiL, dmuk, nbQuad, 
!      &  weight, jac, buildMat, diff, elMat, err
!      &  )
! 
!       err = OK()
!       return
!       end subroutine NodalMixedH    
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine NodalDMixedH
!      &  (
!      &  RW, ED, Hk, PhiH, nbPhiH, L, GradPhiL, nbPhiL, dmuk, nbQuad, 
!      &  weight, jac, buildMat, diff, elMat, err
!      &  )
!       implicit none 
! ! ARGUMENT(S)
!       type(MX3DResiduWorkspace), intent(inout)        :: RW
!       type(ElementData), intent(in)                   :: ED
!       double precision, dimension(:,:), intent(in)    :: Hk
!       double precision, dimension(:,:), intent(in)    :: PhiH
!       integer, intent(in)                             :: nbPhiH
!       double precision, dimension(:), intent(in)      :: L
!       double precision, dimension(:,:,:), intent(in)  :: GradPhiL
!       integer, intent(in)                             :: nbPhiL
!       double precision, dimension(:,:,:,:), intent(in):: dmuk
!       integer, intent(in)                             :: nbQuad
!       double precision, dimension(:), intent(in)      :: weight
!       double precision, intent(in)                    :: jac
!       logical, intent(in)                             :: buildMat
!       logical, intent(in)                             :: diff
!       double precision, dimension(:,:), intent(inout) :: elMat
!       integer, intent(out)                            :: err 
! 
! ! VARIABLE(S)
!       integer                                   :: i            = 0
!       integer                                   :: k            = 0
!       integer                                   :: m            = 0
!       integer                                   :: n            = 0
!       integer                                   :: FINDEX       = 0
!       integer                                   :: LINDEX       = 0
!       integer                                   :: CINDEX       = 0
!       integer                                   :: LOffset      = 0
!       double precision                          :: norm
! 
! ! VERIFICATION
!       if((.not. buildMat) .or. (.not. diff))then
!          err = OK()
!          return
!       endif
!       
! ! VERIFICATION DE DMUK
!       norm = MAXVAL(ABS(dmuk(1:3*nbPhiH,1:3,1:3,1:nbQuad)))      
!       
! ! INITIALISATION
!       LOffset = getElVarOffset(ED,'L',err)
! 
! ! CALCUL DU RW%RESIDU DE PRESSION ET DE CONTINUITE
!       do m = 1, nbPhiL
!          call DZEROS(3*nbPhiH, RW%RESIDU(1:3*nbPhiH))         
! ! INTEGRATION
!          do k = 1, nbQuad
!             do i = 1, 3
!                FINDEX = (i-1)*nbPhiH + 1
!                LINDEX = (i-1)*nbPhiH + nbPhiH
!   
!                RW%RESIDU(FINDEX:LINDEX) =  RW%RESIDU(FINDEX:LINDEX)  +
!      &         (dmuk(1:nbPhiH,1,i,k)*Hk(i,k)*GradPhiL(m,1,k) +
!      &          dmuk(1:nbPhiH,2,i,k)*Hk(i,k)*GradPhiL(m,2,k) +
!      &          dmuk(1:nbPhiH,3,i,k)*Hk(i,k)*GradPhiL(m,3,k))*weight(k)
!             enddo 
! 
!          enddo          
!          RW%RESIDU(1:3*nbPhiH) = RW%RESIDU(1:3*nbPhiH)*ABS(jac)
! 
!          CINDEX = LOffset + m
!          FINDEX = 1
!          LINDEX = 3*nbPhiH
! 
! 
! ! AJOUT A LA MATRICE ELEMENTAIRE
!          elMat(CINDEX,FINDEX:LINDEX) = elMat(CINDEX,FINDEX:LINDEX) 
!      &                               + RW%RESIDU(1:3*nbPhiH)
!       enddo
! 
!       err = OK()
!       return
!       end subroutine NodalDMixedH 
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine NodalRegularizedH
!      &  (
!      &  RW, ED, H, PhiH, nbPhiH, eps, nbQuad, weight, jac, buildMat, 
!      &  diff, elMat, elRHS, err
!      &  )
!       implicit none 
! ! ARGUMENT(S)
!       type(MX3DResiduWorkspace), intent(inout)        :: RW
!       type(ElementData), intent(in)                   :: ED
!       double precision, dimension(:), intent(in)      :: H
!       double precision, dimension(:,:), intent(in)    :: PhiH
!       integer, intent(in)                             :: nbPhiH
!       double precision, intent(in)                    :: eps
!       integer, intent(in)                             :: nbQuad
!       double precision, dimension(:), intent(in)      :: weight
!       double precision, intent(in)                    :: jac
!       logical, intent(in)                             :: buildMat
!       logical, intent(in)                             :: diff
!       double precision, dimension(:,:), intent(inout) :: elMat
!       double precision, dimension(:), intent(inout)   :: elRHS
!       integer, intent(out)                            :: err 
! 
! ! VARIABLE(S)
!       integer                                   :: i            = 0
!       integer                                   :: k            = 0
!       integer                                   :: n            = 0
!       integer                                   :: FINDEX       = 0
!       integer                                   :: LINDEX       = 0
!       integer                                   :: CINDEX       = 0
! 
! ! CONSTRUCTION DU TERME DE MASSE
!       do n = 1, nbPhiH
!          call DZEROS(nbPhiH, RW%RESIDU(1:nbPhiH))
! 
!          do k = 1, nbQuad
!             RW%RESIDU(1:nbPhiH) =
!      &      RW%RESIDU(1:nbPhiH) +
!      &      PhiH(n,k)*weight(k)*PhiH(1:nbPhiH,k) 
!          enddo 
!          RW%RESIDU(1:nbPhiH)=RW%RESIDU(1:nbPhiH)*ABS(jac)*eps
! 
!          do i = 1, 3
!             CINDEX = (i-1)*nbPhiH + n
!             FINDEX = (i-1)*nbPhiH + 1
!             LINDEX = (i-1)*nbPhiH + nbPhiH
! 
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             if(buildMat)then
!                elMat(FINDEX:LINDEX,CINDEX) = 
!      &         elMat(FINDEX:LINDEX,CINDEX) +
!      &         RW%RESIDU(1:nbPhiH)
!             endif
! 
! ! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
!             elRHS(FINDEX:LINDEX) = 
!      &      elRHS(FINDEX:LINDEX) - 
!      &      RW%RESIDU(1:nbPhiH)*H(CINDEX)
!          enddo
!       enddo 
! 
!       err = OK()
!       return
!       end subroutine NodalRegularizedH     
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine NodalCurlCurlH
!      &  (
!      &  RW, ED, H, GradPhiH, GradHk, nbPhiH, rhok, drhok, nbQuad, 
!      &  weight, jac, buildMat, diff, elMat, elRHS, err
!      &  )
!       implicit none 
! ! ARGUMENT(S)
!       type(MX3DResiduWorkspace), intent(inout)        :: RW
!       type(ElementData), intent(in)                   :: ED
!       double precision, dimension(:), intent(in)      :: H
!       double precision, dimension(:,:,:), intent(in)  :: GradPhiH
!       double precision, dimension(:,:,:), intent(in)  :: GradHk 
!       integer, intent(in)                             :: nbPhiH
!       double precision, dimension(:,:,:), intent(in)  :: rhok
!       double precision, dimension(:,:,:,:), intent(in):: drhok
!       integer, intent(in)                             :: nbQuad
!       double precision, dimension(:), intent(in)      :: weight
!       double precision, intent(in)                    :: jac
!       logical, intent(in)                             :: buildMat
!       logical, intent(in)                             :: diff
!       double precision, dimension(:,:), intent(inout) :: elMat
!       double precision, dimension(:), intent(inout)   :: elRHS
!       integer, intent(out)                            :: err 
! 
! ! VARIABLE(S)
!       integer                                   :: i            = 0
!       integer                                   :: k            = 0
!       integer                                   :: n            = 0
!       integer                                   :: FINDEX       = 0
!       integer                                   :: LINDEX       = 0
!       integer                                   :: CINDEX       = 0
!     
! ! CONSTRUCTION DU TERME DE MASSE
!       do n = 1, nbPhiH
!          call DZEROS(3*nbPhiH, RW%VRESIDU(1:3*nbPhiH,1))
!          call DZEROS(3*nbPhiH, RW%VRESIDU(1:3*nbPhiH,2))
!          call DZEROS(3*nbPhiH, RW%VRESIDU(1:3*nbPhiH,3))
! 
!          do k = 1, nbQuad
! ! COLONNE 1 (H1)
!             FINDEX = 1
!             LINDEX = nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,1) = RW%VRESIDU(FINDEX:LINDEX,1) +
!      &      ((rhok(2,2,k)*GradPhiH(n,3,k) - 
!      &        rhok(2,3,k)*GradPhiH(n,2,k))
!      &      *GradPhiH(1:nbPhiH,3,k) 
!      &      -
!      &      (rhok(3,2,k)*GradPhiH(n,3,k) - 
!      &       rhok(3,3,k)*GradPhiH(n,2,k))
!      &      *GradPhiH(1:nbPhiH,2,k))*weight(k) 
!             
!             FINDEX =   nbPhiH + 1
!             LINDEX = 2*nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,1) = RW%VRESIDU(FINDEX:LINDEX,1) +
!      &      (-(rhok(1,2,k)*GradPhiH(n,3,k) - 
!      &         rhok(1,3,k)*GradPhiH(n,2,k))
!      &      *GradPhiH(1:nbPhiH,3,k) 
!      &      +
!      &      (rhok(3,2,k)*GradPhiH(n,3,k) - 
!      &       rhok(3,3,k)*GradPhiH(n,2,k))
!      &      *GradPhiH(1:nbPhiH,1,k))*weight(k) 
!             
!             FINDEX = 2*nbPhiH + 1
!             LINDEX = 3*nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,1) = RW%VRESIDU(FINDEX:LINDEX,1) +
!      &      ((rhok(1,2,k)*GradPhiH(n,3,k) - 
!      &        rhok(1,3,k)*GradPhiH(n,2,k))
!      &      *GradPhiH(1:nbPhiH,2,k) 
!      &      -
!      &      (rhok(2,2,k)*GradPhiH(n,3,k) - 
!      &       rhok(2,3,k)*GradPhiH(n,2,k))
!      &      *GradPhiH(1:nbPhiH,1,k))*weight(k) 
!             
! ! COLONNE 2 (H2)
!             FINDEX = 1
!             LINDEX = nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,2) = RW%VRESIDU(FINDEX:LINDEX,2) +
!      &      ((rhok(2,3,k)*GradPhiH(n,1,k) - 
!      &        rhok(2,1,k)*GradPhiH(n,3,k))
!      &      *GradPhiH(1:nbPhiH,3,k) 
!      &      -
!      &      (rhok(3,3,k)*GradPhiH(n,1,k) - 
!      &       rhok(3,1,k)*GradPhiH(n,3,k))
!      &      *GradPhiH(1:nbPhiH,2,k))*weight(k) 
!             
!             FINDEX =   nbPhiH + 1
!             LINDEX = 2*nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,2) = RW%VRESIDU(FINDEX:LINDEX,2) +
!      &      (-(rhok(1,3,k)*GradPhiH(n,1,k) - 
!      &         rhok(1,1,k)*GradPhiH(n,3,k))
!      &      *GradPhiH(1:nbPhiH,3,k) 
!      &      +
!      &      (rhok(3,3,k)*GradPhiH(n,1,k) - 
!      &       rhok(3,1,k)*GradPhiH(n,3,k))
!      &      *GradPhiH(1:nbPhiH,1,k))*weight(k) 
!             
!             FINDEX = 2*nbPhiH + 1
!             LINDEX = 3*nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,2) = RW%VRESIDU(FINDEX:LINDEX,2) +
!      &      ((rhok(1,3,k)*GradPhiH(n,1,k) - 
!      &        rhok(1,1,k)*GradPhiH(n,3,k))
!      &      *GradPhiH(1:nbPhiH,2,k) 
!      &      -
!      &      (rhok(2,3,k)*GradPhiH(n,1,k) - 
!      &       rhok(2,1,k)*GradPhiH(n,3,k))
!      &      *GradPhiH(1:nbPhiH,1,k))*weight(k) 
! 
! ! COLONNE 3 (H3)
!             FINDEX = 1
!             LINDEX = nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,3) = RW%VRESIDU(FINDEX:LINDEX,3) +
!      &      ((rhok(2,1,k)*GradPhiH(n,2,k) - 
!      &        rhok(2,2,k)*GradPhiH(n,1,k))
!      &      *GradPhiH(1:nbPhiH,3,k) 
!      &      -
!      &      (rhok(3,1,k)*GradPhiH(n,2,k) - 
!      &       rhok(3,2,k)*GradPhiH(n,1,k))
!      &      *GradPhiH(1:nbPhiH,2,k))*weight(k) 
!             
!             FINDEX =   nbPhiH + 1
!             LINDEX = 2*nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,3) = RW%VRESIDU(FINDEX:LINDEX,3) +
!      &      (-(rhok(1,1,k)*GradPhiH(n,2,k) - 
!      &         rhok(1,2,k)*GradPhiH(n,1,k))
!      &      *GradPhiH(1:nbPhiH,3,k) 
!      &      +
!      &      (rhok(3,1,k)*GradPhiH(n,2,k) - 
!      &       rhok(3,2,k)*GradPhiH(n,1,k))
!      &      *GradPhiH(1:nbPhiH,1,k))*weight(k) 
!             
!             FINDEX = 2*nbPhiH + 1
!             LINDEX = 3*nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,3) = RW%VRESIDU(FINDEX:LINDEX,3) +
!      &      ((rhok(1,1,k)*GradPhiH(n,2,k) - 
!      &        rhok(1,2,k)*GradPhiH(n,1,k))
!      &      *GradPhiH(1:nbPhiH,2,k) 
!      &      -
!      &      (rhok(2,1,k)*GradPhiH(n,2,k) - 
!      &       rhok(2,2,k)*GradPhiH(n,1,k))
!      &      *GradPhiH(1:nbPhiH,1,k))*weight(k) 
!          enddo 
!          RW%VRESIDU(1:3*nbPhiH,1:3)=RW%VRESIDU(1:3*nbPhiH,1:3)*ABS(jac)
! 
! ! AJOUT A LA MATRICE ELEMENTAIRE
!          FINDEX = 1
!          LINDEX = 3*nbPhiH
!          if(buildMat)then
!             do i = 1, 3
!                CINDEX = (i-1)*nbPhiH + n
!                elMat(FINDEX:LINDEX,CINDEX) = 
!      &         elMat(FINDEX:LINDEX,CINDEX) + RW%VRESIDU(FINDEX:LINDEX,i)
!             enddo 
!          endif
! 
! ! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
!          do i = 1, 3
!             CINDEX = (i-1)*nbPhiH + n
!             elRHS(FINDEX:LINDEX) = 
!      &      elRHS(FINDEX:LINDEX) - RW%VRESIDU(FINDEX:LINDEX,i)*H(CINDEX)
!          enddo
!       enddo 
!       
! ! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAU
!       call NodalDCurlCurlH
!      &  (
!      &  RW, ED, GradPhiH, GradHk, nbPhiH, drhok, nbQuad, weight, jac, 
!      &  buildMat, diff, elMat, err
!      &  )
!       err = OK()
!       return
!       end subroutine NodalCurlCurlH
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine NodalDCurlCurlH
!      &  (
!      &  RW, ED, GradPhiH, GradHk, nbPhiH, drhok, nbQuad, weight, jac, 
!      &  buildMat, diff, elMat, err
!      &  )
!       implicit none 
! ! ARGUMENT(S)
!       type(MX3DResiduWorkspace), intent(inout)        :: RW
!       type(ElementData), intent(in)                   :: ED
!       double precision, dimension(:,:,:), intent(in)  :: GradPhiH
!       double precision, dimension(:,:,:), intent(in)  :: GradHk 
!       integer, intent(in)                             :: nbPhiH
!       double precision, dimension(:,:,:,:), intent(in):: drhok
!       integer, intent(in)                             :: nbQuad
!       double precision, dimension(:), intent(in)      :: weight
!       double precision, intent(in)                    :: jac
!       logical, intent(in)                             :: buildMat
!       logical, intent(in)                             :: diff
!       double precision, dimension(:,:), intent(inout) :: elMat
!       integer, intent(out)                            :: err 
! 
! ! VARIABLE(S)
!       integer                                   :: i            = 0
!       integer                                   :: k            = 0
!       integer                                   :: n            = 0
!       integer                                   :: FINDEX       = 0
!       integer                                   :: LINDEX       = 0
!       integer                                   :: CINDEX       = 0
!       double precision                          :: norm         = 0.0d0
!       
! ! VERIFICATION
!       if((.not. buildMat) .or. (.not. diff))then
!          err = OK()
!          return
!       endif
! 
! ! VERIFICATION DE DRHOK
!       norm = MAXVAL(ABS(drhok(1:3*nbPhiH,1:3,1:3,1:nbQuad)))
!       
! ! CONSTRUCTION DU TERME DE MASSE
!       do n = 1, nbPhiH
!          call DZEROS(3*nbPhiH, RW%VRESIDU(1:3*nbPhiH,1))
!          call DZEROS(3*nbPhiH, RW%VRESIDU(1:3*nbPhiH,2))
!          call DZEROS(3*nbPhiH, RW%VRESIDU(1:3*nbPhiH,3))
! 
!          do k = 1, nbQuad
! ! COLONNE 1 (H1)
!             CINDEX = n
!             FINDEX = 1
!             LINDEX = nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,1) = RW%VRESIDU(FINDEX:LINDEX,1) +
!      &      ((drhok(CINDEX,2,2,k)*GradHk(1,3,k) - 
!      &        drhok(CINDEX,2,3,k)*GradHk(1,2,k))
!      &      *GradPhiH(1:nbPhiH,3,k) 
!      &      -
!      &      (drhok(CINDEX,3,2,k)*GradHk(1,3,k) - 
!      &       drhok(CINDEX,3,3,k)*GradHk(1,2,k))
!      &      *GradPhiH(1:nbPhiH,2,k))*weight(k) 
!             
!             FINDEX =   nbPhiH + 1
!             LINDEX = 2*nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,1) = RW%VRESIDU(FINDEX:LINDEX,1) +
!      &      (-(drhok(CINDEX,1,2,k)*GradHk(1,3,k) - 
!      &         drhok(CINDEX,1,3,k)*GradHk(1,2,k))
!      &      *GradPhiH(1:nbPhiH,3,k) 
!      &      +
!      &      (drhok(CINDEX,3,2,k)*GradHk(1,3,k) - 
!      &       drhok(CINDEX,3,3,k)*GradHk(1,2,k))
!      &      *GradPhiH(1:nbPhiH,1,k))*weight(k) 
!             
!             FINDEX = 2*nbPhiH + 1
!             LINDEX = 3*nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,1) = RW%VRESIDU(FINDEX:LINDEX,1) +
!      &      ((drhok(CINDEX,1,2,k)*GradHk(1,3,k) - 
!      &        drhok(CINDEX,1,3,k)*GradHk(1,2,k))
!      &      *GradPhiH(1:nbPhiH,2,k) 
!      &      -
!      &      (drhok(CINDEX,2,2,k)*GradHk(1,3,k) - 
!      &       drhok(CINDEX,2,3,k)*GradHk(1,2,k))
!      &      *GradPhiH(1:nbPhiH,1,k))*weight(k) 
!             
! ! COLONNE 2 (H2)
!             CINDEX = nbPhiH + n
!             FINDEX = 1
!             LINDEX = nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,2) = RW%VRESIDU(FINDEX:LINDEX,2) +
!      &      ((drhok(CINDEX,2,3,k)*GradHk(2,1,k) - 
!      &        drhok(CINDEX,2,1,k)*GradHk(2,3,k))
!      &      *GradPhiH(1:nbPhiH,3,k) 
!      &      -
!      &      (drhok(CINDEX,3,3,k)*GradHk(2,1,k) - 
!      &       drhok(CINDEX,3,1,k)*GradHk(2,3,k))
!      &      *GradPhiH(1:nbPhiH,2,k))*weight(k) 
!             
!             FINDEX =   nbPhiH + 1
!             LINDEX = 2*nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,2) = RW%VRESIDU(FINDEX:LINDEX,2) +
!      &      (-(drhok(CINDEX,1,3,k)*GradHk(2,1,k) - 
!      &         drhok(CINDEX,1,1,k)*GradHk(2,3,k))
!      &      *GradPhiH(1:nbPhiH,3,k) 
!      &      +
!      &      (drhok(CINDEX,3,3,k)*GradHk(2,1,k) - 
!      &       drhok(CINDEX,3,1,k)*GradHk(2,3,k))
!      &      *GradPhiH(1:nbPhiH,1,k))*weight(k) 
!             
!             FINDEX = 2*nbPhiH + 1
!             LINDEX = 3*nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,2) = RW%VRESIDU(FINDEX:LINDEX,2) +
!      &      ((drhok(CINDEX,1,3,k)*GradHk(2,1,k) - 
!      &        drhok(CINDEX,1,1,k)*GradHk(2,3,k))
!      &      *GradPhiH(1:nbPhiH,2,k) 
!      &      -
!      &      (drhok(CINDEX,2,3,k)*GradHk(2,1,k) - 
!      &       drhok(CINDEX,2,1,k)*GradHk(2,3,k))
!      &      *GradPhiH(1:nbPhiH,1,k))*weight(k) 
! 
! ! COLONNE 3 (H3)
!             CINDEX = 2*nbPhiH + n
!             FINDEX = 1
!             LINDEX = nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,3) = RW%VRESIDU(FINDEX:LINDEX,3) +
!      &      ((drhok(CINDEX,2,1,k)*GradHk(3,2,k) - 
!      &        drhok(CINDEX,2,2,k)*GradHk(3,1,k))
!      &      *GradPhiH(1:nbPhiH,3,k) 
!      &      -
!      &      (drhok(CINDEX,3,1,k)*GradHk(3,2,k) - 
!      &       drhok(CINDEX,3,2,k)*GradHk(3,1,k))
!      &      *GradPhiH(1:nbPhiH,2,k))*weight(k) 
!             
!             FINDEX =   nbPhiH + 1
!             LINDEX = 2*nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,3) = RW%VRESIDU(FINDEX:LINDEX,3) +
!      &      (-(drhok(CINDEX,1,1,k)*GradHk(3,2,k) - 
!      &         drhok(CINDEX,1,2,k)*GradHk(3,1,k))
!      &      *GradPhiH(1:nbPhiH,3,k) 
!      &      +
!      &      (drhok(CINDEX,3,1,k)*GradHk(3,2,k) - 
!      &       drhok(CINDEX,3,2,k)*GradHk(3,1,k))
!      &      *GradPhiH(1:nbPhiH,1,k))*weight(k) 
!             
!             FINDEX = 2*nbPhiH + 1
!             LINDEX = 3*nbPhiH
!             RW%VRESIDU(FINDEX:LINDEX,3) = RW%VRESIDU(FINDEX:LINDEX,3) +
!      &      ((drhok(CINDEX,1,1,k)*GradHk(3,2,k) - 
!      &        drhok(CINDEX,1,2,k)*GradHk(3,1,k))
!      &      *GradPhiH(1:nbPhiH,2,k) 
!      &      -
!      &      (drhok(CINDEX,2,1,k)*GradHk(3,2,k) - 
!      &       drhok(CINDEX,2,2,k)*GradHk(3,1,k))
!      &      *GradPhiH(1:nbPhiH,1,k))*weight(k) 
!          enddo 
!          RW%VRESIDU(1:3*nbPhiH,1:3)=RW%VRESIDU(1:3*nbPhiH,1:3)*ABS(jac)
! 
! ! AJOUT A LA MATRICE ELEMENTAIRE
!          FINDEX = 1
!          LINDEX = 3*nbPhiH
!          if(buildMat)then
!             do i = 1, 3
!                CINDEX = (i-1)*nbPhiH + n
!                elMat(FINDEX:LINDEX,CINDEX) = 
!      &         elMat(FINDEX:LINDEX,CINDEX) + RW%VRESIDU(FINDEX:LINDEX,i)
!             enddo 
!          endif
!       enddo 
! 
!       err = OK()
!       return
!       end subroutine NodalDCurlCurlH
      