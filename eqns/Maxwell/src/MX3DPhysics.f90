      module MX3DPhysicsMod
      use ErrorMod
      use BlasAddonsMod
      use ConstantMod
      use VectorialInterpolationMod
      
      implicit none 
      integer, parameter                        :: MAXPARAM     = 16

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type, private :: PhysicalQuantity
      character(len=16)                         :: PQType
      double precision, dimension(MAXPARAM)     :: PQParam
      end type PhysicalQuantity
!======================================================================!
!                                                                      !
!======================================================================!
      type :: MXPhysicsData
      private
! DONNEES PHYSIQUES DU PROBLEME
! NOMBRE DE MATERIAUX MAX
      integer                                         :: nbMaterial
      
! PERMEABILITE
      type(PhysicalQuantity), dimension(:), pointer   :: mu    => NULL()
      
! DENSITE DE CHARGE
      type(PhysicalQuantity), dimension(:), pointer   :: rho   => NULL()

! PERMITIVITE  
      type(PhysicalQuantity), dimension(:), pointer   :: eps   => NULL()

! GESTION D'INITIALISATION 
      logical                                   :: INITIALIZED  =.false.
      end type MXPhysicsData
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                   :: NORM2
      private                                   :: NORMAL
      private                                   :: GRADNORMAL
      contains
      
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPhysicsInitialize(PD, nbMaterial, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)        :: PD
      integer, intent(in)                       :: nbMaterial
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: material 
      
! ALLOCATION 
      allocate(PD%mu(nbMaterial+1), stat=err)
      if(err==0) allocate(PD%rho(nbMaterial+1), stat=err)
      if(err==0) allocate(PD%eps(nbMaterial+1), stat=err)
      if(err /=0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'MXPhysicsInitialize')
         return
      endif
      PD%nbMaterial = nbMaterial
      
! INITIALISATION
      do material = 1, PD%nbMaterial
         PD%mu(material)%PQType               = 'CONSTANT'
         PD%mu(material)%PQParam(1:MAXPARAM)  = 1.0d0
         PD%rho(material)%PQType              = 'CONSTANT'
         PD%rho(material)%PQParam(1:MAXPARAM) = 1.0d0
         PD%eps(material)%PQType              = 'CONSTANT'
         PD%eps(material)%PQParam(1:MAXPARAM) = 1.0d0 
      enddo 
      PD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine MXPhysicsInitialize
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine MXPhysicsSet(PD, name, material, PQType , PQParam, err)
      implicit none 
! ARGUMENT
      type(MXPhysicsData), intent(inout)        :: PD
      character(len=*), intent(in)              :: name
      integer, intent(in)                       :: material
      character(len=*), intent(in)              :: PQType
      double precision, dimension(:), intent(in):: PQParam
      integer, intent(out)                      :: err                     
      
! VERIFICATION
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! CORPS DE LA FONCTION      
      select case(trim(name))
      case('MU')         
         PD%mu(material)%PQType               = trim(PQType)
         PD%mu(material)%PQParam(1:MAXPARAM)  = PQParam(1:MAXPARAM)
   
      case('RHO')
         PD%rho(material)%PQType              = trim(PQType)
         PD%rho(material)%PQParam(1:MAXPARAM) = PQParam(1:MAXPARAM)
      
      case('EPS')
         PD%eps(material)%PQType              = trim(PQType)
         PD%eps(material)%PQParam(1:MAXPARAM) = PQParam(1:MAXPARAM)
         
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
      end select
         
      err = OK()
      return 
      end subroutine MXPhysicsSet
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isMXPhysicsInitialized(PD)
      implicit none
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD

      isMXPhysicsInitialized = PD%INITIALIZED
      return
      end function isMXPhysicsInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPhysicsFinalize(PD, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(out)                            :: err 
      
! FINALISATION 
      deallocate(PD%mu)
      deallocate(PD%rho)
      deallocate(PD%eps)
      
      nullify(PD%mu)
      nullify(PD%rho)
      nullify(PD%eps)
      
      PD%nbMaterial = 0
      
      PD%INITIALIZED = .false.     

      err = OK()
      return
      end subroutine MXPhysicsFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPermeability(PD, material, n, Hk, muk, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: material
      integer, intent(in)                             :: n
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:,:), intent(out) :: muk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k   
      double precision                          :: mu0
      double precision                          :: muMax
      double precision                          :: mean
      double precision                          :: stddev

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'Permeability')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif
      
! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%mu(material)%PQType))
      case('CONSTANT')
         do k = 1, n
            muk(1,1,k) = PD%mu(material)%PQParam(1)
            muk(2,1,k) = 0.0d0
            muk(3,1,k) = 0.0d0
            
            muk(1,2,k) = 0.0d0
            muk(2,2,k) = PD%mu(material)%PQParam(1)
            muk(3,2,k) = 0.0d0            
            
            muk(1,3,k) = 0.0d0
            muk(2,3,k) = 0.0d0
            muk(3,3,k) = PD%mu(material)%PQParam(1)          
         enddo
         err = OK()
         
      case('NORMAL')
         mu0    = PD%mu(material)%PQParam(1)
         muMax  = PD%mu(material)%PQParam(2)
         mean   = PD%mu(material)%PQParam(3)
         stddev = PD%mu(material)%PQParam(4)
         
         call NormalMu(PD, n, mu0, muMax, mean, stddev, Hk, muk, err)
         
      case default
         muk(1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'Permeability')
        return
      end select

      return
      end subroutine MXPermeability
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXGradPermeability(PD, material, n, Hk, Gradmuk, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: material
      integer, intent(in)                             :: n
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:,:,:), intent(out) :: Gradmuk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k   
      double precision                          :: mu0
      double precision                          :: muMax
      double precision                          :: mean
      double precision                          :: stddev

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'Permeability')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif
      
! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%mu(material)%PQType))
      case('CONSTANT')
         Gradmuk(1:3,1:3,1:3,1:n) = 0.0d0
         err = OK()
         
      case('NORMAL')
         mu0    = PD%mu(material)%PQParam(1)
         muMax  = PD%mu(material)%PQParam(2)
         mean   = PD%mu(material)%PQParam(3)
         stddev = PD%mu(material)%PQParam(4)
         
         call GradNormalMu(PD,n,mu0,muMax,mean,stddev,Hk,Gradmuk,err)
         
      case default
         Gradmuk(1:3,1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'Permeability')
        return
      end select

      return
      end subroutine MXGradPermeability
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXDPermeability(PD,material,m,n,HVI,Hk,dmuk,dU,err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      type(VectInterp), intent(in)                       :: HVI
      double precision, dimension(:,:), intent(in)       :: Hk
      double precision, dimension(:,:,:,:), intent(out)  :: dmuk
      double precision, intent(in)                       :: dU
      integer, intent(out)                               :: err
      
! VARIABLE(S)
      double precision                          :: mu0
      double precision                          :: muMax
      double precision                          :: mean
      double precision                          :: stddev

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'DPermeability')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! EVALUATION DE LA VISCOSITE
      select case(trim(PD%mu(material)%PQType))
      case('CONSTANT')
         dmuk(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()
         
      case('NORMAL')
         mu0    = PD%mu(material)%PQParam(1)
         muMax  = PD%mu(material)%PQParam(2)
         mean   = PD%mu(material)%PQParam(3)
         stddev = PD%mu(material)%PQParam(4)
         
         call DNormalMu(PD,n,mu0,muMax,mean,stddev,HVI,Hk,dmuk,err)

      case default 
         dmuk(1:m,1:3,1:3,1:n) = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DPermeability')
         return
      end select

      return
      end subroutine MXDPermeability
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXDGradPermeability
     &   (
     &   PD, material, m, n, HVI, Hk, dGradmuk, dU, err
     &   )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      type(VectInterp), intent(in)                       :: HVI
      double precision, dimension(:,:), intent(in)       :: Hk
      double precision, dimension(:,:,:,:,:), intent(out):: dGradmuk
      double precision, intent(in)                       :: dU
      integer, intent(out)                               :: err

! VARIABLE(S)
      integer                                   :: k   
      double precision                          :: mu0
      double precision                          :: muMax
      double precision                          :: mean
      double precision                          :: stddev

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'Permeability')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif
      
! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%mu(material)%PQType))
      case('CONSTANT')
         DGradmuk(1:3,1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()
         
      case('NORMAL')
         mu0    = PD%mu(material)%PQParam(1)
         muMax  = PD%mu(material)%PQParam(2)
         mean   = PD%mu(material)%PQParam(3)
         stddev = PD%mu(material)%PQParam(4)
         
         call DGradNormalMu
     &   (
     &   PD, n, mu0, muMax, mean, stddev, HVI, Hk, DGradmuk, err
     &   )
         
      case default
         DGradmuk(1:3,1:m,1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'Permeability')
        return
      end select

      return
      end subroutine MXDGradPermeability      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXResistivity(PD, material, n, CurlHk, rhok, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: material
      integer, intent(in)                             :: n
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:,:,:), intent(out) :: rhok
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k 
      double precision                          :: E0
      double precision                          :: Jc
      double precision                          :: r
      double precision                          :: rhoMin
      double precision                          :: rhoMax

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'Resistivity')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%rho(material)%PQType))
      case('CONSTANT')
         do k = 1, n
            rhok(1,1,k) = PD%rho(material)%PQParam(1)
            rhok(2,1,k) = 0.0d0
            rhok(3,1,k) = 0.0d0
            
            rhok(1,2,k) = 0.0d0
            rhok(2,2,k) = PD%rho(material)%PQParam(1)
            rhok(3,2,k) = 0.0d0            
            
            rhok(1,3,k) = 0.0d0
            rhok(2,3,k) = 0.0d0
            rhok(3,3,k) = PD%rho(material)%PQParam(1)           
         enddo
         err = OK()
         
      case('POWERLAW')
         E0     = PD%rho(material)%PQParam(1)
         Jc     = PD%rho(material)%PQParam(2)
         r      = PD%rho(material)%PQParam(3)
         rhoMin = PD%rho(material)%PQParam(4)
         rhoMax = PD%rho(material)%PQParam(5)
         
         call PowerLawRho
     &   (
     &   PD, n, E0, Jc, r, rhoMin, rhoMax, CurlHk, rhok, err
     &   )

      case default
         rhok(1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'Resistivity')
        return
      end select

      return
      end subroutine MXResistivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXDResistivity
     &   (
     &   PD, material, m, n, HVI, CurlHk, drhok, dU, err
     &   )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      type(VectInterp), intent(in)                       :: HVI
      double precision, dimension(:,:), intent(in)       :: CurlHk
      double precision, dimension(:,:,:,:), intent(out)  :: drhok
      double precision, intent(in)                       :: dU
      integer, intent(out)                               :: err
      
! VARIABLES
      double precision                          :: E0
      double precision                          :: Jc
      double precision                          :: r
      double precision                          :: rhoMin
      double precision                          :: rhoMax

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'DResistivity')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! EVALUATION DE LA VISCOSITE
      select case(trim(PD%rho(material)%PQType))
      case('CONSTANT')
         drhok(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()
         
      case('POWERLAW')
         E0     = PD%rho(material)%PQParam(1)
         Jc     = PD%rho(material)%PQParam(2)
         r      = PD%rho(material)%PQParam(3)
         rhoMin = PD%rho(material)%PQParam(4)
         rhoMax = PD%rho(material)%PQParam(5)
         
         call DPowerLawRho
     &   (
     &   PD, n, E0, Jc, r, rhoMin, rhoMax, HVI, CurlHk, drhok, err
     &   )

      case default 
         drhok(1:m,1:3,1:3,1:n) = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DResistivity')
         return
      end select

      return
      end subroutine MXDResistivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPermitivity(PD, material, n, epsk, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: material
      integer, intent(in)                             :: n
      double precision, dimension(:,:,:), intent(out) :: epsk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k     

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'Permitivity')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%eps(material)%PQType))
      case('CONSTANT')
         do k = 1, n
            epsk(1,1,k) = PD%eps(material)%PQParam(1)
            epsk(2,1,k) = 0.0d0
            epsk(3,1,k) = 0.0d0
            
            epsk(1,2,k) = 0.0d0
            epsk(2,2,k) = PD%eps(material)%PQParam(1)
            epsk(3,2,k) = 0.0d0            
            
            epsk(1,3,k) = 0.0d0
            epsk(2,3,k) = 0.0d0
            epsk(3,3,k) = PD%eps(material)%PQParam(1)           
         enddo
         err = OK()

      case default
         epsk(1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'Permitivity')
        return
      end select

      return
      end subroutine MXPermitivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXDPermitivity(PD, material, m, n, depsk, dU, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      double precision, dimension(:,:,:,:), intent(out)  :: depsk
      double precision, intent(in)                       :: dU
      integer, intent(out)                               :: err

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'DPermitivity')
         return
      endif

      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! EVALUATION DE LA VISCOSITE
      select case(trim(PD%eps(material)%PQType))
      case('CONSTANT')
         depsk(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

      case default 
         depsk(1:m,1:3,1:3,1:n) = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DPermitivity')
         return
      end select

      return
      end subroutine MXDPermitivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PowerLawRho
     &   (
     &   PD, n, E0, Jc, r, rhoMIn, rhoMax, CurlHk, rhok, err
     &   )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: E0
      double precision, intent(in)                    :: Jc
      double precision, intent(in)                    :: r
      double precision, intent(in)                    :: rhoMin
      double precision, intent(in)                    :: rhoMax
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:,:,:), intent(out) :: rhok
      integer, intent(out)                            :: err
      

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: rho
      double precision                          :: CurlHNorm

! CALCUL DE LA VISCOSITE SELON LA LOI DE PUISSANCE
      do k = 1, n
         CurlHNorm = NORM2(CurlHk(1:3,k))
         rho       = (CurlHNorm/abs(Jc))**(r-1.0d0)
         rho       = E0*rho/abs(Jc)         
         if(rho < rhoMin) rho = rhoMin
!          if(rho > rhoMax) call DOE(1)
         if(rho > rhoMax) rho = rhoMax
              
         rhok(1,1,k) = rho
         rhok(2,1,k) = 0.0d0
         rhok(3,1,k) = 0.0d0
         
         rhok(1,2,k) = 0.0d0
         rhok(2,2,k) = rho
         rhok(3,2,k) = 0.0d0            
         
         rhok(1,3,k) = 0.0d0
         rhok(2,3,k) = 0.0d0
         rhok(3,3,k) = rho  
      enddo 
      

      err = OK()
      return
      end subroutine PowerLawRho
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DPowerLawRho
     &   (
     &   PD, n, E0, Jc, r, rhoMIn, rhoMax, HVI, CurlHk, drhok, err
     &   )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: n
      double precision, intent(in)                       :: E0
      double precision, intent(in)                       :: Jc
      double precision, intent(in)                       :: r
      double precision, intent(in)                    :: rhoMin
      double precision, intent(in)                    :: rhoMax
      type(VectInterp), intent(in)                       :: HVI
      double precision, dimension(:,:), intent(in)       :: CurlHk
      double precision, dimension(:,:,:,:), intent(out)  :: drhok
      integer, intent(out)                               :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      integer                                   :: nbPhiH
      double precision                          :: invDu
      double precision                          :: CurlHkPdUnNorm
      double precision                          :: CurlHkMdUnNorm
      double precision, dimension(3)            :: CurlHkdUn
      double precision                          :: drho
      double precision                          :: rhoM
      double precision                          :: rhoP

! INITIALISATION
      invDu  = 0.5d0/CST_DU
      
! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiH = getNbVI(HVI)

      do k = 1, n
         do i = 1, nbPhiH
! ON SHIFT A DROITE DE dU 
            call ShiftBkVICurl
     &      (
     &      HVI, CST_DU, CurlHk(1:3,k), i, k, CurlHkdUn(1:3), err
     &      )
            CurlHkPdUnNorm = NORM2(CurlHkdUn)

! ON SHIFT A GAUCHE DE dU 
            call ShiftBkVICurl
     &      (
     &      HVI, -CST_DU, CurlHk(1:3,k), i, k, CurlHkdUn(1:3), err
     &      )
            CurlHkMdUnNorm = NORM2(CurlHkdUn)

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE
            rhoM = (CurlHkMdUnNorm/abs(Jc))**(r-1)
            rhoM = E0*rhoM/abs(Jc)
            if(rhoM < rhoMin) rhoM = rhoMin
            if(rhoM > rhoMax) rhoM = rhoMax
                       
            rhoP = (CurlHkPdUnNorm/abs(Jc))**(r-1)
            rhoP = E0*rhoP/abs(Jc)
            if(rhoP < rhoMin) rhoP = rhoMin
            if(rhoP > rhoMax) rhoP = rhoMax
            
            drho = (rhoP - rhoM)*invDu          
            drhok(i,1,1,k) = drho
            drhok(i,2,1,k) = 0.0d0
            drhok(i,3,1,k) = 0.0d0
            
            drhok(i,1,2,k) = 0.0d0
            drhok(i,2,2,k) = drho
            drhok(i,3,2,k) = 0.0d0            
            
            drhok(i,1,3,k) = 0.0d0
            drhok(i,2,3,k) = 0.0d0
            drhok(i,3,3,k) = drho  
         enddo 
      enddo 

      err = OK()
      return
      end subroutine DPowerLawRho
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NormalMu(PD, n, mu0, muMax, mean, stddev, Hk, muk, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: mu0
      double precision, intent(in)                    :: muMax
      double precision, intent(in)                    :: mean
      double precision, intent(in)                    :: stddev      
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:,:), intent(out) :: muk
      integer, intent(out)                            :: err
      

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: mu

! INITIALISATION

! CALCUL DE LA VISCOSITE SELON LA LOI DE PUISSANCE
      do k = 1, n
         mu = mu0*(muMax*NORMAL(Hk(1:3,k), mean, stddev) + 1.0d0)
         
         muk(1,1,k) = mu
         muk(2,1,k) = 0.0d0
         muk(3,1,k) = 0.0d0
         
         muk(1,2,k) = 0.0d0
         muk(2,2,k) = mu
         muk(3,2,k) = 0.0d0            
         
         muk(1,3,k) = 0.0d0
         muk(2,3,k) = 0.0d0
         muk(3,3,k) = mu  
      enddo 

      err = OK()
      return
      end subroutine NormalMu
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DNormalMu(PD,n,mu0,muMax,mean,stddev,HVI,Hk,dmuk,err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: n
      double precision, intent(in)                       :: mu0
      double precision, intent(in)                       :: muMax
      double precision, intent(in)                       :: mean
      double precision, intent(in)                       :: stddev 
      type(VectInterp), intent(in)                       :: HVI
      double precision, dimension(:,:), intent(in)       :: Hk
      double precision, dimension(:,:,:,:), intent(out)  :: dmuk
      integer, intent(out)                               :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      integer                                   :: nbPhiH
      double precision                          :: invDu
      double precision, dimension(3)            :: HkdUn
      double precision                          :: dmu
      double precision                          :: muM
      double precision                          :: muP

! INITIALISATION
      invDu = 0.5d0/CST_DU
      
! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiH = getNbVI(HVI)

      do k = 1, n
         do i = 1, nbPhiH
! ON SHIFT A DROITE DE dU 
            call ShiftBkVI
     &      (
     &      HVI, CST_DU, Hk(1:3,k), i, k, HkdUn(1:3), err
     &      )
            muP = mu0*muMax*NORMAL(HkdUn(1:3), mean, stddev)

! ON SHIFT A GAUCHE DE dU 
            call ShiftBkVI
     &      (
     &      HVI, -CST_DU, Hk(1:3,k), i, k, HkdUn(1:3), err
     &      )
            muM = mu0*muMax*NORMAL(HkdUn(1:3), mean, stddev)

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE           
            dmu = (muP - muM)*invDu          
            dmuk(i,1,1,k) = dmu
            dmuk(i,2,1,k) = 0.0d0
            dmuk(i,3,1,k) = 0.0d0
            
            dmuk(i,1,2,k) = 0.0d0
            dmuk(i,2,2,k) = dmu
            dmuk(i,3,2,k) = 0.0d0            
            
            dmuk(i,1,3,k) = 0.0d0
            dmuk(i,2,3,k) = 0.0d0
            dmuk(i,3,3,k) = dmu  
         enddo 
      enddo 

      err = OK()
      return
      end subroutine DNormalMu   
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GradNormalMu(PD,n,mu0,muMax,mean,stddev,Hk,Gradmuk,err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: n
      double precision, intent(in)                       :: mu0
      double precision, intent(in)                       :: muMax
      double precision, intent(in)                       :: mean
      double precision, intent(in)                       :: stddev      
      double precision, dimension(:,:), intent(in)       :: Hk
      double precision, dimension(:,:,:,:), intent(out)  :: Gradmuk
      integer, intent(out)                               :: err
      
! VARIABLE(S)
      integer                                   :: k
      double precision, dimension(3)            :: Gradmu
      
! CALCUL DE LA VISCOSITE SELON LA LOI DE PUISSANCE
      do k = 1, n
         
         Gradmu = mu0*muMax*GRADNORMAL(Hk(1:3,k), mean, stddev)
         
         GradMuk(1:3,1,1,k) = GradMu    
         GradMuk(1:3,2,1,k) = (/0.0d0  , 0.0d0  , 0.0d0  /)
         GradMuk(1:3,3,1,k) = (/0.0d0  , 0.0d0  , 0.0d0  /)           
     
         GradMuk(1:3,1,2,k) = (/0.0d0  , 0.0d0  , 0.0d0  /)
         GradMuk(1:3,2,2,k) = GradMu
         GradMuk(1:3,3,2,k) = (/0.0d0  , 0.0d0  , 0.0d0  /)                                 
         
         GradMuk(1:3,1,3,k) = (/0.0d0  , 0.0d0  , 0.0d0  /)
         GradMuk(1:3,2,3,k) = (/0.0d0  , 0.0d0  , 0.0d0  /)
         GradMuk(1:3,3,3,k) = GradMu
      enddo 

      err = OK()
      return
      end subroutine GradNormalMu   
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGradNormalMu
     &   (
     &   PD,n,mu0,muMax,mean,stddev,HVI,Hk,DGradmuk,err
     &   )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: n
      double precision, intent(in)                       :: mu0
      double precision, intent(in)                       :: muMax
      double precision, intent(in)                       :: mean
      double precision, intent(in)                       :: stddev  
      type(VectInterp), intent(in)                       :: HVI
      double precision, dimension(:,:), intent(in)       :: Hk
      double precision, dimension(:,:,:,:,:), intent(out):: DGradmuk
      integer, intent(out)                               :: err
      

! VARIABLE(S)
      integer                                   :: i 
      integer                                   :: nbPhiH
      integer                                   :: j
      integer                                   :: k
      double precision, dimension(3)            :: DGradmu
      double precision, dimension(3)            :: HkPdUn
      double precision, dimension(3)            :: HkMdUn
      double precision                          :: invDu
      
! INITIALISATION
      invDu = 0.5d0/CST_DU
      
! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiH = getNbVI(HVI)

      do k = 1, n
         do i = 1, nbPhiH
! ON SHIFT A DROITE DE dU 
            call ShiftBkVI
     &      (
     &      HVI, CST_DU, Hk(1:3,k), i, k, HkPdUn(1:3), err
     &      )

! ON SHIFT A GAUCHE DE dU 
            call ShiftBkVI
     &      (
     &      HVI, -CST_DU, Hk(1:3,k), i, k, HkMdUn(1:3), err
     &      )
     
            DGradmu = mu0*muMax*invDu*
     &                (GRADNORMAL(HkPdUn(1:3), mean, stddev)
     &              -  GRADNORMAL(HkMdUn(1:3), mean, stddev))

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE      
            DGradMuk(1:3,i,1,1,k) = DGradmu
            DGradMuk(1:3,i,2,1,k) = (/0.0d0  , 0.0d0  , 0.0d0  /)
            DGradMuk(1:3,i,3,1,k) = (/0.0d0  , 0.0d0  , 0.0d0  /)
            
            DGradMuk(1:3,i,1,2,k) = (/0.0d0  , 0.0d0  , 0.0d0  /)
            DGradMuk(1:3,i,2,2,k) = DGradmu
            DGradMuk(1:3,i,3,2,k) = (/0.0d0  , 0.0d0  , 0.0d0  /)            
            
            DGradMuk(1:3,i,1,3,k) = (/0.0d0  , 0.0d0  , 0.0d0  /)
            DGradMuk(1:3,i,2,3,k) = (/0.0d0  , 0.0d0  , 0.0d0  /)
            DGradMuk(1:3,i,3,3,k) = DGradmu  
         enddo 
      enddo 

      err = OK()
      return
      end subroutine DGradNormalMu       
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function NORM2(V)
      implicit none 
! ARGUMENT
      double precision, dimension(3)         :: V
      
      NORM2 = DSQRT(V(1)*V(1) + V(2)*V(2) + V(3)*V(3))
      return 
      end function NORM2
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function NORMAL(x, mu, sigma)
      implicit none 
! ARGUMENT
      double precision, dimension(3), intent(in)   :: x
      double precision, intent(in)                 :: mu
      double precision, intent(in)                 :: sigma
      
      
      NORMAL = EXP(-0.5d0*((NORM2(x)-mu)/sigma)**2.0d0)
      if(NORMAL < epsilon(1.0d0)) NORMAL = 0.0d0
      return 
      end function NORMAL  
!======================================================================!
!                                                                      !
!======================================================================!
      function GRADNORMAL(x, mu, sigma)
      implicit none 
      double precision, dimension(3)               :: GRADNORMAL
! ARGUMENT
      double precision, dimension(3), intent(in)   :: x
      double precision, intent(in)                 :: mu
      double precision, intent(in)                 :: sigma
      
! VARIABLE
      double precision                             :: nrm2x
      
! CORPS DE LA FONCTION    
      nrm2x = NORM2(x)
      
      GRADNORMAL = -x*(nrm2x-mu)*NORMAL(x,mu,sigma)/(sigma*sigma*nrm2x)
      
      return 
      end function GRADNORMAL 
!======================================================================!
!                                                                      !
!======================================================================!
      end module MX3DPhysicsMod