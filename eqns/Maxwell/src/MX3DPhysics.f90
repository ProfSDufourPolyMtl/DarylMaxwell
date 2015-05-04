      module MX3DPhysicsMod
      use ErrorMod
      use BlasAddonsMod
      use ConstantMod
      use MX3DPreisachMod
      use VectorialInterpolationMod
      
      implicit none 
      integer, parameter                        :: MAXPARAM     = 16

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type, private :: PhysicalProperty
      character(len=16)                         :: PQType
      double precision, dimension(MAXPARAM)     :: PQParam
      end type PhysicalProperty
!======================================================================!
!                                                                      !
!======================================================================!
      type :: MXPhysicsData
      private
! DONNEES PHYSIQUES DU PROBLEME
! NOMBRE DE MATERIAUX MAX
      integer                                         :: nbMaterial
      
! PERMEABILITE
      type(PhysicalProperty), dimension(:), pointer   :: mu    => NULL()
      
! DENSITE DE CHARGE
      type(PhysicalProperty), dimension(:), pointer   :: rho   => NULL()

! PERMITTIVITE  
      type(PhysicalProperty), dimension(:), pointer   :: eps   => NULL()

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
      subroutine MXPermeability(PD, PRD, material, e, n, Hk, muk, diff,
     &                          err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      type(PreisachData), intent(inout)               :: PRD
      integer, intent(in)                             :: material
      integer, intent(in)                             :: e
      integer, intent(in)                             :: n
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:,:), intent(out) :: muk
      logical, intent(in)                             :: diff
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k   
      double precision                          :: mu0
      double precision                          :: muMax
      double precision                          :: mean
      double precision                          :: stddev
      double precision, dimension(3)            :: M

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'Permeability')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'Permeability')
         return
      endif

! EVALUATION DE LA PERMEABILITE      
      select case(trim(PD%mu(material)%PQType))

! MU CONSTANT ISOTROPE      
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

! MU CONSTANT ANISOTROPE
      case('ANISOTROPE')
         do k = 1, n
            muk(1,1,k) = PD%mu(material)%PQParam(1)
            muk(2,1,k) = 0.0d0
            muk(3,1,k) = 0.0d0
            
            muk(1,2,k) = 0.0d0
            muk(2,2,k) = PD%mu(material)%PQParam(2)
            muk(3,2,k) = 0.0d0            
            
            muk(1,3,k) = 0.0d0
            muk(2,3,k) = 0.0d0
            muk(3,3,k) = PD%mu(material)%PQParam(3)          
         enddo
         err = OK()

! MU SUIVANT UNE LOI NORMALE
      case('NORMAL')
         mu0    = PD%mu(material)%PQParam(1)
         muMax  = PD%mu(material)%PQParam(2)
         mean   = PD%mu(material)%PQParam(3)
         stddev = PD%mu(material)%PQParam(4)
         
         call NormalMu(PD, n, mu0, muMax, mean, stddev, Hk, muk, err)

! MODELE DE PREISACH 3D
      case('PREISACH')
         if( diff )then
            message = 'Preisach n''est pas compatible avec la methode&
     & de Newton'
            err = FAILURE()
            call WriteErrMessage(err, 'Permeability', message)
            return
         endif

         do k = 1, n
            call MXPreisach
     &           (
     &           PRD%GlobalAB(material)%AB, PRD%GlobalPH(e,k)%PH,
     &           .false., Hk(1:3,k), muk(1:3,1:3,k), .false., M, err
     &           )
         enddo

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
      type(MXPhysicsData), intent(inout)                :: PD
      integer, intent(in)                               :: material
      integer, intent(in)                               :: n
      double precision, dimension(:,:), intent(in)      :: Hk
      double precision, dimension(:,:,:,:), intent(out) :: Gradmuk
      integer, intent(out)                              :: err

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
      
! EVALUATION DE LA DERIVEE DE LA PERMEABILITE 
      select case(trim(PD%mu(material)%PQType))

! MU CONSTANT ISOTROPE
      case('CONSTANT')
         Gradmuk(1:3,1:3,1:3,1:n) = 0.0d0
         err = OK()

! MU CONSTANT ANISOTROPE
      case('ANISOTROPE')
         Gradmuk(1:3,1:3,1:3,1:n) = 0.0d0
         err = OK()
         
! MU SUIVANT UNE LOI NORMALE
      case('NORMAL')  
         mu0    = PD%mu(material)%PQParam(1)
         muMax  = PD%mu(material)%PQParam(2)
         mean   = PD%mu(material)%PQParam(3)
         stddev = PD%mu(material)%PQParam(4)
         
         call GradNormalMu(PD,n,mu0,muMax,mean,stddev,Hk,Gradmuk,err)

! MODELE DE PREISACH 3D
         case('PREISACH')
         Gradmuk(1:3,1:3,1:3,1:n) = 0.0d0
         err = OK()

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
      integer                                   :: k   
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

! EVALUATION DE LA PERMEABILITE
      select case(trim(PD%mu(material)%PQType))

! MU CONSTANT ISOTROPE
      case('CONSTANT')
         dmuk(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

! MU CONSTANT ANISOTROPE
      case('ANISOTROPE')
         dmuk(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

! MU SUIVANT UNE LOI NORMALE
      case('NORMAL')
         mu0    = PD%mu(material)%PQParam(1)
         muMax  = PD%mu(material)%PQParam(2)
         mean   = PD%mu(material)%PQParam(3)
         stddev = PD%mu(material)%PQParam(4)
         
         call DNormalMu(PD,n,mu0,muMax,mean,stddev,HVI,Hk,dmuk,err)

! MODELE DE PREISACH 3D
         case('PREISACH')
         dmuk(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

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
      
! EVALUATION DE LA PERMEABILITE
      select case(trim(PD%mu(material)%PQType))

! MU CONSTANT ISOTROPE
      case('CONSTANT')
         DGradmuk(1:3,1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()
         
! MU CONSTANT ANISOTROPE
      case('ANISOTROPE')
         DGradmuk(1:3,1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

! MU SUIVANT UNE LOI NORMALE
      case('NORMAL')
         mu0    = PD%mu(material)%PQParam(1)
         muMax  = PD%mu(material)%PQParam(2)
         mean   = PD%mu(material)%PQParam(3)
         stddev = PD%mu(material)%PQParam(4)
         
         call DGradNormalMu
     &   (
     &   PD, n, mu0, muMax, mean, stddev, HVI, Hk, dGradmuk, err
     &   )

! MODELE DE PREISACH 3D
         case('PREISACH')
         DGradmuk(1:3,1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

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
      subroutine MXFluxDensity( PD, PRD, material, e, n, Hk, calculateM,
     &                          ChampBk, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      type(PreisachData), intent(inout)               :: PRD
      integer, intent(in)                             :: material
      integer, intent(in)                             :: e
      integer, intent(in)                             :: n
      double precision, dimension(:,:), intent(in)    :: Hk
      logical, intent(in)                             :: calculateM
      double precision, dimension(:,:), intent(out)   :: ChampBk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: mu
      double precision                          :: mu0
      double precision                          :: muMax
      double precision                          :: mean
      double precision                          :: stddev
      
      double precision, dimension(3)            :: Mk
      double precision, dimension(3,3)          :: muk

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'FluxDensity')
         return
      endif

      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'FluxDensity')
         return
      endif
      
! EVALUATION DE LA DENSITE DE FLUX MAGNETIQUE
      select case(trim(PD%mu(material)%PQType))

! MU CONSTANT ISOTROPE
      case('CONSTANT')
         mu = PD%mu(material)%PQParam(1)
         do k = 1, n
            ChampBk(1,k) = mu*Hk(1,k)
            ChampBk(2,k) = mu*Hk(2,k)
            ChampBk(3,k) = mu*Hk(3,k)
         enddo
         err = OK()
         
! MU CONSTANT ANISOTROPE
      case('ANISOTROPE')
         do k = 1, n
            ChampBk(1,k) = PD%mu(material)%PQParam(1)*Hk(1,k)
            ChampBk(2,k) = PD%mu(material)%PQParam(2)*Hk(2,k)
            ChampBk(3,k) = PD%mu(material)%PQParam(3)*Hk(3,k)
         enddo
         err = OK()

! MU SUIVANT UNE LOI NORMALE
      case('NORMAL')
         mu0      = PD%mu(material)%PQParam(1)
         muMax    = PD%mu(material)%PQParam(2)
         mean     = PD%mu(material)%PQParam(3)
         stddev   = PD%mu(material)%PQParam(4)

      call NormalB
     &   (
     &   PD, n, mu0, muMax, mean, stddev, Hk, ChampBk, err
     &   )

! MODELE DE PREISACH 3D
      case('PREISACH')
         mu0 = PD%mu(material)%PQParam(1)
         
         do k = 1, n
            call MXPreisach
     &           (
     &           PRD%GlobalAB(material)%AB, PRD%GlobalPH(e,k)%PH, 
     &           .true., Hk(1:3,k), muk, calculateM, Mk, err
     &           )

            ChampBk(1,k) = mu0*(Hk(1,k)+Mk(1))
            ChampBk(2,k) = mu0*(Hk(2,k)+Mk(2))
            ChampBk(3,k) = mu0*(Hk(3,k)+Mk(3))
         enddo
         
      case default
         ChampBk(1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'FluxDensity')
        return
      end select
         

      end subroutine MXFluxDensity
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

! EVALUATION DE LA RESISTIVITE
      select case(trim(PD%rho(material)%PQType))

! RHO CONSTANT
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
         
! RHO SUIVANT UNE LOI DE PUISSANCE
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

! EVALUATION DE LA RESISTIVITE
      select case(trim(PD%rho(material)%PQType))

! RHO CONSTANT
      case('CONSTANT')
         drhok(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()
         
! RHO SUIVANT UNE LOI DE PUISSANCE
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
      subroutine MXPermittivity(PD, material, n, epsk, err)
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
         call WriteErrMessage(err, 'Permittivity')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! EVALUATION DE LA PERMITTIVITE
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
         call WriteErrMessage(err, 'Permittivity')
        return
      end select

      return
      end subroutine MXPermittivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXDPermittivity(PD, material, m, n, depsk, dU, err)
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
         call WriteErrMessage(err, 'DPermittivity')
         return
      endif

      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! EVALUATION DE LA PERMITTIVITE
      select case(trim(PD%eps(material)%PQType))
      case('CONSTANT')
         depsk(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

      case default 
         depsk(1:m,1:3,1:3,1:n) = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DPermittivity')
         return
      end select

      return
      end subroutine MXDPermittivity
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

! CALCUL DE LA RESISTIVITE SELON LA LOI DE PUISSANCE
      do k = 1, n
         CurlHNorm = NORM2(CurlHk(1:3,k))
         rho       = (CurlHNorm/abs(Jc))**(r-1.0d0)
         rho       = E0*rho/abs(Jc)         
         if(rho < rhoMin) rho = rhoMin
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
            rhoM = (CurlHkMdUnNorm/abs(Jc))**(r-1.0d0)
            rhoM = E0*rhoM/abs(Jc)
            if(rhoM < rhoMin) rhoM = rhoMin
            if(rhoM > rhoMax) rhoM = rhoMax
                       
            rhoP = (CurlHkPdUnNorm/abs(Jc))**(r-1.0d0)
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
      subroutine NormalB
     &   (
     &   PD, n, mu0, muMax, mean, stddev, Hk, ChampBk, err
     &   )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: mu0
      double precision, intent(in)                    :: muMax
      double precision, intent(in)                    :: mean
      double precision, intent(in)                    :: stddev      
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:,:), intent(out)   :: champBk
      integer, intent(out)                            :: err
      

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: chi
      double precision                          :: nrm2H

! INITIALISATION

! CALCUL DE LA DENSITE DE FLUX MAGNETIQUE
 
         do k = 1, n
            
            nrm2H = NORM2(Hk(1:3,k));
            
            if(nrm2H < epsilon(1.0d0))then
               ChampBk(1:3,k) = 0.0d0
            else

               chi   = sqrt(CST_PI/2.0d0)*stddev*(muMax-1.0d0)*
     &               ERF((nrm2H-mean)/(sqrt(2.0d0)*stddev))/nrm2H

            ChampBk(1,k) = mu0*( 1.0d0 + chi )*Hk(1,k)
            ChampBk(2,k) = mu0*( 1.0d0 + chi )*Hk(2,k)
            ChampBk(3,k) = mu0*( 1.0d0 + chi )*Hk(3,k)
            endif
         enddo

      err = OK()
      return
      end subroutine NormalB      
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function NORM2(V)
      implicit none 
! ARGUMENT
      double precision, dimension(3)         :: V
      
      NORM2 = SQRT(V(1)*V(1) + V(2)*V(2) + V(3)*V(3))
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