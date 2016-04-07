      module MX3DPhysicsMod
      use ErrorMod
      use BlasAddonsMod
      use ConstantMod
      use MX3DHistoryMod
      use MX3DPreisachMod
      use VectorialInterpolationMod
      
      implicit none 
      integer, parameter                           :: MAXPARAM = 16

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type, private :: PhysicalProperty
      character(len=32)                            :: PQType
      double precision, dimension(MAXPARAM)        :: PQParam
      end type PhysicalProperty
!======================================================================!
!                                                                      !
!======================================================================!
      type :: MXPhysicsData
      private
! DONNEES PHYSIQUES DU PROBLEME

! HISTORY
      type(MXHistoryData), pointer                 :: HD       => NULL()

! NOMBRE DE MATERIAUX MAX
      integer                                      :: nbMaterial
      
! PERMEABILITE
      type(PhysicalProperty),dimension(:),pointer  :: mu       => NULL()
      
! DENSITE DE CHARGE
      type(PhysicalProperty),dimension(:),pointer  :: rho      => NULL()

! GESTION D'INITIALISATION 
      logical                                   :: INITIALIZED = .false.
      end type MXPhysicsData
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                   :: NORM2
      private                                   :: NORMAL
      private                                   :: ERRORFUNCTION
      contains
      
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPhysicsInitialize( PD, HD, nbMaterial, err )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)           :: PD
      type(MXHistoryData), pointer, intent(inout)  :: HD
      integer, intent(in)                          :: nbMaterial
      integer, intent(out)                         :: err
      
! VARIABLES
      integer                                      :: material 
      
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: message  = ''
      character(len=CST_BUFFLEN)                   :: from     = ''

! INITIALISATION
      from = 'MXPhysicsInitialize'

! CONNECTION A LA STRUCTURE D'HISTORIQUE
      if(associated(HD))then 
         if(isMXHistoryInitialized(HD))then 
            PD%HD => HD
         else
            err     = FAILURE()
            message = 'Donnees de l''historique non initialisees'
            call WriteErrMessage( err, from, message )
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'History => NULL()')
      endif

! ALLOCATION 
      allocate(PD%mu(nbMaterial+1), stat=err)
      if(err==0) allocate(PD%rho(nbMaterial+1), stat=err)
      if(err /=0)then 
         err = MEMORY_ERR()
         call WriteErrMessage( err, from )
         return
      endif
      PD%nbMaterial = nbMaterial
      
! INITIALISATION
      do material = 1, PD%nbMaterial
         PD%mu(material)%PQType               = 'CONSTANT'
         PD%mu(material)%PQParam(1:MAXPARAM)  = 1.0d0
         PD%rho(material)%PQType              = 'CONSTANT'
         PD%rho(material)%PQParam(1:MAXPARAM) = 1.0d0
      enddo 
      PD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine MXPhysicsInitialize
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine MXPhysicsSet( PD, name, material, PQType, PQParam, 
     &                         err )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      character(len=*), intent(in)                    :: name
      integer, intent(in)                             :: material
      character(len=*), intent(in)                    :: PQType
      double precision, dimension(:), intent(in)      :: PQParam
      integer, intent(out)                            :: err                
      
! VERIFICATION
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! CORPS DE LA FONCTION      
      select case(trim(name))

   ! PERMEABILITE
      case('MU')         
         PD%mu(material)%PQType               = trim(PQType)
         PD%mu(material)%PQParam(1:MAXPARAM)  = PQParam(1:MAXPARAM)
      
      ! CAS PREISACH
         if( trim(PQtype) == 'PREISACH' )then
            call startRecording( PD%HD, material, PQType )
            call InitializeAlphaBeta( material, PD%nbMaterial,
     &         PQParam, err )
         endif
   
   ! RESISTIVITE
      case('RHO')
         PD%rho(material)%PQType              = trim(PQType)
         PD%rho(material)%PQParam(1:MAXPARAM) = PQParam(1:MAXPARAM)
               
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
      logical function isMXPhysicsInitialized( PD )
      implicit none
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD

      isMXPhysicsInitialized = PD%INITIALIZED
      return
      end function isMXPhysicsInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPhysicsFinalize( PD, err )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(out)                               :: err 
      
! FINALISATION 
      deallocate(PD%mu)
      deallocate(PD%rho)
      
      nullify(PD%HD)
      nullify(PD%mu)
      nullify(PD%rho)
      
! DESALLOCATION DES DONNEES DU MODELE DE PREISACH
      call FinalizeAlphaBeta( PD%nbMaterial, err )
      
      PD%nbMaterial = 0
      
      PD%INITIALIZED = .false.     

      err = OK()
      return
      end subroutine MXPhysicsFinalize
!======================================================================!
!                                                                      !
!                  CHOIX DU MODELE POUR LES PROPRIETES                 !
!                                                                      !
!======================================================================!
      subroutine MXPermeability( PD, material, e, n, Hk, muk, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: e
      integer, intent(in)                                :: n
      double precision, dimension(:,:), intent(in)       :: Hk
      double precision, dimension(:,:,:), intent(out)    :: muk
      integer, intent(out)                               :: err

! VARIABLE(S)
      integer                                      :: k
      type(VectorPreisach),dimension(:),pointer    :: VP => NULL() 

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''

! INITIALISATION
      from = 'MXPermeability'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         message = 'Donnees physiques non initialisees'
         call WriteErrMessage( err, from )
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage( err, from )
         return
      endif

! EVALUATION DE LA PERMEABILITE      
      select case(trim(PD%mu(material)%PQType))

! MU CONSTANT ISOTROPE      
      case('CONSTANT')
         do k = 1, n
            muk(1,1:3,k) = (/ PD%mu(material)%PQParam(1),0.0d0,0.0d0 /)
            muk(2,1:3,k) = (/ 0.0d0,PD%mu(material)%PQParam(1),0.0d0 /)
            muk(3,1:3,k) = (/ 0.0d0,0.0d0,PD%mu(material)%PQParam(1) /)         
         enddo
         err = OK()

! MU CONSTANT ANISOTROPE
      case('ANISOTROPE')
         do k = 1, n
            muk(1,1:3,k) = (/ PD%mu(material)%PQParam(1),0.0d0,0.0d0 /)
            muk(2,1:3,k) = (/ 0.0d0,PD%mu(material)%PQParam(2),0.0d0 /)
            muk(3,1:3,k) = (/ 0.0d0,0.0d0,PD%mu(material)%PQParam(3) /)         
         enddo
         err = OK()

! MU SUIVANT UNE TANGENTE HYPERBOLIQUE
      case('TANH')
         do k = 1, n
            call TanhMu( 
     &         PD%mu(material)%PQParam, Hk(1:3,k), muk(1:3,1:3,k), err )
         enddo

! MU SUIVANT UNE LOI NORMALE
      case('NORMAL')
         do k = 1, n
            call NormalMu(
     &         PD%mu(material)%PQParam, Hk(1:3,k), muk(1:3,1:3,k), err )
         enddo

! MODELE DE PREISACH 3D
      case('PREISACH')

   ! RECUPERATION DE L'HISTORIQUE
         call getVectorPreisach( PD%HD, VP, e, err )

   ! CALCUL DE LA PERMEABILITE
         do k = 1, n
            call PreisachMu( VP(k), Hk(1:3,k), muk(1:3,1:3,k), err )
         enddo

   ! DEALLOCATION DU POINTEUR
         nullify(VP)

! EXEMPLE NEW MODEL
!      case('NEWMODEL')
!         do k = 1, n
!            call NewModelMu(
!     &         PD%mu(material)%PQParam, Hk(1:3,k), muk(1:3,1:3,k), err )
!         enddo
!         err = OK()

      case default
         muk(1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage( err, from )
        return

      end select

      return
      end subroutine MXPermeability
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXDPermeability( PD, material, e, m, n, HVI, Hk, 
     &                            dmuk, err )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: e
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      type(VectInterp), intent(in)                       :: HVI
      double precision, dimension(:,:), intent(in)       :: Hk
      double precision, dimension(:,:,:,:), intent(out)  :: dmuk
      integer, intent(out)                               :: err
      
! VARIABLE(S)
      integer                                      :: k
      type(VectorPreisach),dimension(:),pointer    :: VP => NULL() 

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''

! INITIALISATION
      from = 'MXDPermeability'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage( err, from )
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage( err, from )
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

! MU SUIVANT UNE TANGENTE HYPERBOLIQUE
      case('TANH')
         do k = 1, n
            call DTanhMu(
     &         PD%mu(material)%PQParam, HVI, k, Hk(1:3,k), 
     &         dmuk(1:m,1:3,1:3,k), err )
         enddo

! MU SUIVANT UNE LOI NORMALE
      case('NORMAL')
         do k = 1, n
            call DNormalMu(
     &         PD%mu(material)%PQParam, HVI, k, Hk(1:3,k), 
     &         dmuk(1:m,1:3,1:3,k), err )
         enddo

! MODELE DE PREISACH 3D
      case('PREISACH')

   ! RECUPERATION DE L'HISTORIQUE
         call getVectorPreisach( PD%HD, VP, e, err )

   ! CALCUL DE LA PERMEABILITE
         do k = 1, n
            call DPreisachMu( VP(k), HVI, k, Hk(1:3,k),
     &         dmuk(1:m,1:3,1:3,k), err )
         enddo

   ! DEALLOCATION DU POINTEUR
         nullify(VP)

! EXEMPLE NEW MODEL
!       case('NEWMODEL')
!          do k = 1, n
!             call DNewModelMu(
!      &         PD%mu(material)%PQParam, Hk(1:3,k), 
!      &            dmuk(1:m,1:3,1:3,k), err )
!          enddo
!          err = OK()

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
      subroutine MXGradPermeability( PD, material, n, Hk, GradMuk, err )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                :: PD
      integer, intent(in)                               :: material
      integer, intent(in)                               :: n
      double precision, dimension(:,:), intent(in)      :: Hk
      double precision, dimension(:,:,:,:), intent(out) :: GradMuk
      integer, intent(out)                              :: err

! VARIABLE(S)
      integer                                            :: k   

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
      
! EVALUATION DU GRADIENT DE LA PERMEABILITE 
      select case(trim(PD%mu(material)%PQType))

! MU CONSTANT ISOTROPE
      case('CONSTANT')
         GradMuk(1:3,1:3,1:3,1:n) = 0.0d0
         err = OK()

! MU CONSTANT ANISOTROPE
      case('ANISOTROPE')
         GradMuk(1:3,1:3,1:3,1:n) = 0.0d0
         err = OK()

! MU SUIVANT UNE TANGENTE HYPERBOLIQUE
      case('TANH')  
         Gradmuk(1:3,1:3,1:3,1:n) = 0.0d0
         err = OK()

! MU SUIVANT UNE LOI NORMALE
      case('NORMAL')  
         GradMuk(1:3,1:3,1:3,1:n) = 0.0d0
         err = OK()

! MODELE DE PREISACH 3D
      case('PREISACH')
         GradMuk(1:3,1:3,1:3,1:n) = 0.0d0
         err = OK()

! EXEMPLE NEW MODEL
!       case('NEWMODEL')
!          do k = 1, n
!             call GradNewModelMu(
!      &         PD%mu(material)%PQParam, Hk(1:3,k), 
!      &            GradMuk(1:3,1:3,1:3,k), err )
!          enddo
!          err = OK()

      case default
         GradMuk(1:3,1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'Permeability')
         return
      end select

      return
      end subroutine MXGradPermeability
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXDGradPermeability( PD, material, m, n, HVI, Hk,
     &                                dGradMuk, err )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      type(VectInterp), intent(in)                       :: HVI
      double precision, dimension(:,:), intent(in)       :: Hk
      double precision, dimension(:,:,:,:,:), intent(out):: dGradMuk
      integer, intent(out)                               :: err

! VARIABLE(S)
      integer                                            :: k   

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
      
! EVALUATION DE LA VARIATION DU GRADIENT DE LA PERMEABILITE
      select case(trim(PD%mu(material)%PQType))

! MU CONSTANT ISOTROPE
      case('CONSTANT')
         DGradMuk(1:3,1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()
         
! MU CONSTANT ANISOTROPE
      case('ANISOTROPE')
         DGradMuk(1:3,1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

! MU SUIVANT UNE TANGENTE HYPERBOLQUE
      case('TANH')
         DGradMuk(1:3,1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

! MU SUIVANT UNE LOI NORMALE
      case('NORMAL')
         DGradMuk(1:3,1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

! MODELE DE PREISACH 3D
      case('PREISACH')
         DGradMuk(1:3,1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

! EXEMPLE NEW MODEL
!       case('NEWMODEL')
!          do k = 1, n
!             call DGradNewModelMu(
!      &         PD%mu(material)%PQParam, Hk(1:3,k), 
!      &            DGradmuk(1:3,1:m,1:3,1:3,k), err )
!          enddo
!          err = OK()

      case default
         DGradMuk(1:3,1:m,1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'Permeability')
         return
      end select

      return
      end subroutine MXDGradPermeability      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXFluxDensity( PD, material, e, n, Hk, Bk,
     &                          err )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: e
      integer, intent(in)                                :: n
      double precision, dimension(:,:), intent(in)       :: Hk
      double precision, dimension(:,:), intent(out)      :: Bk
      integer, intent(out)                               :: err

! VARIABLE(S)
      integer                                      :: k
      type(VectorPreisach),dimension(:),pointer    :: VP => NULL() 

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''

! INITIALISATION
      from = 'MXFluxDensity'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage( err, from )
         return
      endif

      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage( err, from )
         return
      endif
      
! EVALUATION DE LA DENSITE DE FLUX MAGNETIQUE
      select case(trim(PD%mu(material)%PQType))

! MU CONSTANT ISOTROPE
      case('CONSTANT')
         do k = 1, n
            Bk(1:3,k) = PD%mu(material)%PQParam(1)*Hk(1:3,k)
         enddo
         err = OK()
         
! MU CONSTANT ANISOTROPE
      case('ANISOTROPE')
         do k = 1, n
            Bk(1,k) = PD%mu(material)%PQParam(1)*Hk(1,k)
            Bk(2,k) = PD%mu(material)%PQParam(2)*Hk(2,k)
            Bk(3,k) = PD%mu(material)%PQParam(3)*Hk(3,k)
         enddo
         err = OK()

! MU SUIVANT UNE TANGENTE HYPERBOLIQUE
      case('TANH')
         do k = 1, n
            call TanhB(
     &         PD%mu(material)%PQParam, Hk(1:3,k), Bk(1:3,k), err )
         enddo

! MU SUIVANT UNE LOI NORMALE
      case('NORMAL')
         do k = 1, n
            call NormalB(
     &         PD%mu(material)%PQParam, Hk(1:3,k), Bk(1:3,k), err )
         enddo

! MODELE DE PREISACH 3D
      case('PREISACH')

   ! RECUPERATION DE L'HISTORIQUE
         call getVectorPreisach( PD%HD, VP, e, err )

   ! CALCUL DE LA PERMEABILITE
         do k = 1, n
            call PreisachB( VP(k), Hk(1:3,k), Bk(1:3,k), err )
         enddo

   ! DEALLOCATION DU POINTEUR
         nullify(VP)

! EXEMPLE NEW MODEL
!       case('NEWMODEL')
!          do k = 1, n
!             call NewModelB(
!      &         PD%mu(material)%PQParam, Hk(1:3,k), Bk(1:3,k), err )
!          enddo
!          err = OK()
         
      case default
         Bk(1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'FluxDensity')
         return

      end select
      
      return 
      end subroutine MXFluxDensity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXResistivity( PD, material, n, Hk, Jk, rhok, err )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: n
      double precision, dimension(:,:), intent(in)       :: Hk
      double precision, dimension(:,:), intent(in)       :: Jk
      double precision, dimension(:,:,:), intent(out)    :: rhok
      integer, intent(out)                               :: err

! VARIABLE(S)
      integer                                            :: k
      double precision                                   :: Jc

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
            rhok(1,1:3,k) = (/PD%rho(material)%PQParam(1),0.0d0,0.0d0/)
            rhok(2,1:3,k) = (/0.0d0,PD%rho(material)%PQParam(1),0.0d0/)
            rhok(3,1:3,k) = (/0.0d0,0.0d0,PD%rho(material)%PQParam(1)/)          
         enddo
         err = OK()

! RHO CONSTANT ANISOTROPE
      case('ANISOTROPE')
         do k = 1, n
            rhok(1,1:3,k) = (/PD%rho(material)%PQParam(1),0.0d0,0.0d0/)
            rhok(2,1:3,k) = (/0.0d0,PD%rho(material)%PQParam(2),0.0d0/)
            rhok(3,1:3,k) = (/0.0d0,0.0d0,PD%rho(material)%PQParam(3)/) 
         enddo
         err = OK()
         
! RHO SUIVANT UNE LOI DE PUISSANCE
      case('POWERLAW')
         do k = 1, n
            Jc = PD%rho(material)%PQParam(2)
            call PowerLawRho(
     &         PD%rho(material)%PQParam, Jc, Jk(1:3,k), rhok(1:3,1:3,k),
     &         err )
         enddo

! RHO SUIVANT UNE LOI DE PUISSANCE AVEC JC(B) POLYNOMIAL
      case('POWERLAW_JCBPOLY')
         do k = 1, n
            Jc = JCBPOLY( PD%rho(material)%PQParam(2),
     &         PD%rho(material)%PQParam(4:8),
     &         PD%mu(material)%PQParam(1), Hk(1:3,k) )
            call PowerLawRho(
     &         PD%rho(material)%PQParam, Jc, Jk(1:3,k), rhok(1:3,1:3,k), 
     &         err )
         enddo

! RHO SUIVANT UNE LOI DE PUISSANCE AVEC JC(B) EXPONENTIEL
      case('POWERLAW_JCBEXP')
         do k = 1, n
            Jc = JCBEXP( PD%rho(material)%PQParam(2),
     &         PD%rho(material)%PQParam(4), PD%rho(material)%PQParam(5),
     &         PD%mu(material)%PQParam(1), Hk(1:3,k) )
            call PowerLawRho(
     &         PD%rho(material)%PQParam, Jc, Jk(1:3,k), rhok(1:3,1:3,k),
     &         err )
         enddo

! RHO SUIVANT UNE LOI DE PUISSANCE AVEC JC(B) KIM ANDERSON GENERALISE
      case('POWERLAW_JCBKIM')
         do k = 1, n
            Jc = JCBKIM( PD%rho(material)%PQParam(2),
     &         PD%rho(material)%PQParam(4), PD%rho(material)%PQParam(5),
     &         PD%rho(material)%PQParam(6), 
     &         PD%mu(material)%PQParam(1), Hk(1:3,k) )
            call PowerLawRho(
     &         PD%rho(material)%PQParam, Jc, Jk(1:3,k), rhok(1:3,1:3,k),
     &         err )
         enddo

! RHO SUIVANT UNE LOI DE PERCOLATION
      case('PERCOLATION')
         do k = 1, n
            Jc = PD%rho(material)%PQParam(2)
            call PercolationRho(
     &         PD%rho(material)%PQParam, Jc, Jk(1:3,k), rhok(1:3,1:3,k),
     &         err )
         enddo

! RHO SUIVANT UNE LOI DE PERCOLATION AVEC JC(B) POLYNOMIAL
      case('PERCOLATION_JCBPOLY')
         do k = 1, n
            Jc = JCBPOLY( PD%rho(material)%PQParam(2),
     &         PD%rho(material)%PQParam(5:9),
     &         PD%mu(material)%PQParam(1), Hk(1:3,k) )
            call PercolationRho(
     &         PD%rho(material)%PQParam, Jc, Jk(1:3,k), rhok(1:3,1:3,k),
     &         err )
         enddo

! RHO SUIVANT UNE LOI DE PERCOLATION AVEC JC(B) EXPONENTIEL
      case('PERCOLATION_JCBEXP')
         do k = 1, n
            Jc = JCBEXP( PD%rho(material)%PQParam(2),
     &         PD%rho(material)%PQParam(5), PD%rho(material)%PQParam(6),
     &         PD%mu(material)%PQParam(1), Hk(1:3,k) )
            call PercolationRho(
     &         PD%rho(material)%PQParam, Jc, Jk(1:3,k), rhok(1:3,1:3,k),
     &         err )
         enddo

! RHO SUIVANT UNE LOI DE PERCOLATION AVEC JC(B) KIM ANDERSON GENERALISE
      case('PERCOLATION_JCBKIM')
         do k = 1, n
            Jc = JCBKIM( PD%rho(material)%PQParam(2),
     &         PD%rho(material)%PQParam(5), PD%rho(material)%PQParam(6),
     &         PD%rho(material)%PQParam(7), 
     &         PD%mu(material)%PQParam(1), Hk(1:3,k) )
            call PercolationRho(
     &         PD%rho(material)%PQParam, Jc, Jk(1:3,k), rhok(1:3,1:3,k),
     &         err )
         enddo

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
      subroutine MXDResistivity( PD, material, m, n, HVI, Hk, Jk,
     &                           drhok, err )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      type(VectInterp), intent(in)                       :: HVI
      double precision, dimension(:,:), intent(in)       :: Hk
      double precision, dimension(:,:), intent(in)       :: Jk
      double precision, dimension(:,:,:,:), intent(out)  :: drhok
      integer, intent(out)                               :: err
      
! VARIABLE(S)
      integer                                            :: k
      double precision                                   :: Jc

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

! RHO CONSTANT ANISOTROPE
      case('ANISOTROPE')
         drhok(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

! RHO SUIVANT UNE LOI DE PUISSANCE
      case('POWERLAW')
         do k = 1, n
            Jc = PD%rho(material)%PQParam(2)
            call DPowerLawRho(
     &         PD%rho(material)%PQParam, Jc, HVI, k, Jk(1:3,k),
     &         drhok(1:m,1:3,1:3,k), err )
         enddo

! RHO SUIVANT UNE LOI DE PUISSANCE AVEC JC(B) POLYNOMIAL
      case('POWERLAW_JCBPOLY')
         do k = 1, n
            Jc = JCBPOLY( PD%rho(material)%PQParam(2),
     &         PD%rho(material)%PQParam(4:8),
     &         PD%mu(material)%PQParam(1), Hk(1:3,k) )
            call DPowerLawRho(
     &         PD%rho(material)%PQParam, Jc, HVI, k, Jk(1:3,k),
     &         drhok(1:m,1:3,1:3,k), err )
         enddo

! RHO SUIVANT UNE LOI DE PUISSANCE AVEC JC(B) EXPONENTIEL
      case('POWERLAW_JCBEXP')
         do k = 1, n
            Jc = JCBEXP( PD%rho(material)%PQParam(2),
     &         PD%rho(material)%PQParam(4), PD%rho(material)%PQParam(5),
     &         PD%mu(material)%PQParam(1), Hk(1:3,k) )
            call DPowerLawRho(
     &         PD%rho(material)%PQParam, Jc, HVI, k, Jk(1:3,k),
     &         drhok(1:m,1:3,1:3,k), err )
         enddo

! RHO SUIVANT UNE LOI DE PUISSANCE AVEC JC(B) KIM ANDERSON GENERALISE
      case('POWERLAW_JCBKIM')
         do k = 1, n
            Jc = JCBKIM( PD%rho(material)%PQParam(2),
     &         PD%rho(material)%PQParam(4), PD%rho(material)%PQParam(5),
     &         PD%rho(material)%PQParam(6), 
     &         PD%mu(material)%PQParam(1), Hk(1:3,k) )
            call DPowerLawRho(
     &         PD%rho(material)%PQParam, Jc, HVI, k, Jk(1:3,k),
     &         drhok(1:m,1:3,1:3,k), err )
         enddo

! RHO SUIVANT UNE LOI DE PERCOLATION
      case('PERCOLATION')
         do k = 1, n
            Jc = PD%rho(material)%PQParam(2)
            call DPercolationRho(
     &         PD%rho(material)%PQParam, Jc, HVI, k, Jk(1:3,k),
     &         drhok(1:m,1:3,1:3,k), err )
         enddo

! RHO SUIVANT UNE LOI DE PERCOLATION AVEC JC(B) POLYNOMIAL
      case('PERCOLATION_JCBPOLY')
         do k = 1, n
            Jc = JCBPOLY( PD%rho(material)%PQParam(2),
     &         PD%rho(material)%PQParam(5:9),
     &         PD%mu(material)%PQParam(1), Hk(1:3,k) )
            call DPercolationRho(
     &         PD%rho(material)%PQParam, Jc, HVI, k, Jk(1:3,k),
     &         drhok(1:m,1:3,1:3,k), err )
         enddo

! RHO SUIVANT UNE LOI DE PERCOLATION AVEC JC(B) EXPONENTIEL
      case('PERCOLATION_JCBEXP')
         do k = 1, n
            Jc = JCBEXP( PD%rho(material)%PQParam(2),
     &         PD%rho(material)%PQParam(5), PD%rho(material)%PQParam(6),
     &         PD%mu(material)%PQParam(1), Hk(1:3,k) )
            call DPercolationRho(
     &         PD%rho(material)%PQParam, Jc, HVI, k, Jk(1:3,k),
     &         drhok(1:m,1:3,1:3,k), err )
         enddo

! RHO SUIVANT UNE LOI DE PERCOLATION AVEC JC(B) KIM ANDERSON GENERALISE
      case('PERCOLATION_JCBKIM')
         do k = 1, n
            Jc = JCBKIM( PD%rho(material)%PQParam(2),
     &         PD%rho(material)%PQParam(5), PD%rho(material)%PQParam(6),
     &         PD%rho(material)%PQParam(7), 
     &         PD%mu(material)%PQParam(1), Hk(1:3,k) )
            call DPercolationRho(
     &         PD%rho(material)%PQParam, Jc, HVI, k, Jk(1:3,k),
     &         drhok(1:m,1:3,1:3,k), err )
         enddo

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
!                  CALCUL DES PROPRIETES DES MATERIAUX                 !
!                                                                      !
!======================================================================!
      subroutine TanhMu( PQParam, Hk, muk, err )
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: PQParam
      double precision, dimension(:), intent(in)      :: Hk
      double precision, dimension(:,:), intent(out)   :: muk
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      double precision                          :: mu
      double precision                          :: mu0, muMax, sigma

! INITIALISATION
      mu0   = PQParam(1)
      muMax = PQParam(2)
      sigma = PQParam(3)

! CALCUL DE LA PERMEABILITE SUIVANT UNE TANGENTE HYPERBOLIQUE 
      mu = mu0 + mu0*(muMax-1.0d0)*COSH(NORM2(Hk(1:3))/sigma)**(-2.0d0) 
      muk(1,1:3) = (/ mu , 0.0d0 , 0.0d0 /)
      muk(2,1:3) = (/ 0.0d0 , mu , 0.0d0 /)
      muk(3,1:3) = (/ 0.0d0 , 0.0d0 , mu /) 

      err = OK()

      return
      end subroutine TanhMu
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DTanhMu( PQParam, HVI, k, Hk, dmuk, err )
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: PQParam
      type(VectInterp), intent(in)                    :: HVI
      integer, intent(in)                             :: k
      double precision, dimension(:), intent(in)      :: Hk
      double precision, dimension(:,:,:), intent(out) :: dmuk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: nbPhiH
      double precision                          :: invDu
      double precision, dimension(3)            :: HkdUn
      double precision                          :: muM, muP, dmu
      double precision                          :: mu0, muMax, sigma 

! INITIALISATION
      invDu = 0.5d0/CST_DU
      mu0   = PQParam(1)
      muMax = PQParam(2)
      sigma = PQParam(3)
      
! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiH = getNbVI(HVI)

      do i = 1, nbPhiH
! ON SHIFT A DROITE DE dU 
         call ShiftBkVI( HVI, CST_DU, Hk(1:3), i, k, HkdUn(1:3), err )  
         muP = mu0 + mu0*(muMax-1.0d0)*COSH(NORM2(HkdUn(1:3)))**(-2.0d0) 

! ON SHIFT A GAUCHE DE dU 
         call ShiftBkVI( HVI,-CST_DU, Hk(1:3), i, k, HkdUn(1:3), err )
         muM = mu0 + mu0*(muMax-1.0d0)*COSH(NORM2(HkdUn(1:3)))**(-2.0d0) 

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE           
         dmu = (muP - muM)*invDu  
         dmuk(i,1,1:3) = (/ dmu , 0.0d0 , 0.0d0 /)
         dmuk(i,2,1:3) = (/ 0.0d0 , dmu , 0.0d0 /)
         dmuk(i,3,1:3) = (/ 0.0d0 , 0.0d0 , dmu /)         
      enddo 

      err = OK()

      return
      end subroutine DTanhMu  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TanhB( PQParam, Hk, Bk, err )
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: PQParam      
      double precision, dimension(:), intent(in)      :: Hk
      double precision, dimension(:), intent(out)     :: Bk
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      double precision                          :: normH
      double precision                          :: mu0, muMax, sigma

! INITIALISATION
      mu0   = PQParam(1)
      muMax = PQParam(2)
      sigma = PQParam(3)

! CALCUL DE LA DENSITE DE FLUX MAGNETIQUE SUIVANT TANGENTE HYPERBOLIQUE
      normH = NORM2(Hk(1:3));   
      if(normH < epsilon(1.0d0))then
         Bk(1:3) = mu0*muMax*Hk(1:3)
      else
         Bk(1:3) = mu0*( 1.0d0 + sigma*(muMax-1.0d0)*
     &      TANH(normH/sigma)/normH )*Hk(1:3)
      endif

      err = OK()
      
      return
      end subroutine TanhB
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NormalMu( PQParam, Hk, muk, err )
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: PQParam
      double precision, dimension(:), intent(in)      :: Hk
      double precision, dimension(:,:), intent(out)   :: muk
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      double precision                          :: mu
      double precision                          :: mu0, muMax, sigma 

! INITIALISATION
      mu0   = PQParam(1)
      muMax = PQParam(2)
      sigma = PQParam(3)

! CALCUL DE LA PERMEABILITE SUIVANT UNE LOI NORMALE
      mu = mu0 + mu0*(muMax-1.0d0)*NORMAL(NORM2(Hk(1:3)),sigma)   
      muk(1,1:3) = (/ mu , 0.0d0 , 0.0d0 /)
      muk(2,1:3) = (/ 0.0d0 , mu , 0.0d0 /)
      muk(3,1:3) = (/ 0.0d0 , 0.0d0 , mu /) 

      err = OK()

      return
      end subroutine NormalMu
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DNormalMu( PQParam, HVI, k, Hk, dmuk, err )
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: PQParam
      type(VectInterp), intent(in)                    :: HVI
      integer, intent(in)                             :: k
      double precision, dimension(:), intent(in)      :: Hk
      double precision, dimension(:,:,:), intent(out) :: dmuk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: nbPhiH
      double precision                          :: invDu
      double precision, dimension(3)            :: HkdUn
      double precision                          :: muM, muP, dmu
      double precision                          :: mu0, muMax, sigma 

! INITIALISATION
      invDu = 0.5d0/CST_DU
      mu0   = PQParam(1)
      muMax = PQParam(2)
      sigma = PQParam(3)
      
! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiH = getNbVI(HVI)

      do i = 1, nbPhiH
! ON SHIFT A DROITE DE dU 
         call ShiftBkVI( HVI, CST_DU, Hk(1:3), i, k, HkdUn(1:3), err )
         muP = mu0 + mu0*(muMax-1.0d0)*NORMAL(NORM2(HkdUn(1:3)),sigma)

! ON SHIFT A GAUCHE DE dU 
         call ShiftBkVI( HVI,-CST_DU, Hk(1:3), i, k, HkdUn(1:3), err )
         muM = mu0 + mu0*(muMax-1.0d0)*NORMAL(NORM2(HkdUn(1:3)),sigma)

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE           
         dmu = (muP - muM)*invDu  
         dmuk(i,1,1:3) = (/ dmu , 0.0d0 , 0.0d0 /)
         dmuk(i,2,1:3) = (/ 0.0d0 , dmu , 0.0d0 /)
         dmuk(i,3,1:3) = (/ 0.0d0 , 0.0d0 , dmu /)         
      enddo 

      return
      end subroutine DNormalMu     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NormalB( PQParam, Hk, Bk, err )
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: PQParam      
      double precision, dimension(:), intent(in)      :: Hk
      double precision, dimension(:), intent(out)     :: Bk
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      double precision                          :: normH
      double precision                          :: mu0, muMax, sigma 

! INITIALISATION
      mu0   = PQParam(1)
      muMax = PQParam(2)
      sigma = PQParam(3)

! CALCUL DE LA DENSITE DE FLUX MAGNETIQUE SUIVANT UNE LOI NORMALE
      normH = NORM2(Hk(1:3));   
      if(normH < epsilon(1.0d0))then
         Bk(1:3) = mu0*muMax*Hk(1:3)
      else
         Bk(1:3) = mu0*( 1.0d0 + (muMax-1.0d0)*
     &           ERRORFUNCTION(normH,sigma)/normH )*Hk(1:3)
      endif

      err = OK()

      return
      end subroutine NormalB 
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function NORMAL( x, sigma )
      implicit none 
! ARGUMENT
      double precision, intent(in)                 :: x
      double precision, intent(in)                 :: sigma
      
      NORMAL = EXP(-0.5d0*(x/sigma)**2.0d0)
      if(NORMAL < epsilon(1.0d0)) NORMAL = 0.0d0
      
      return 
      end function NORMAL
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function ERRORFUNCTION( x, sigma )
      implicit none 
! ARGUMENT
      double precision, intent(in)                 :: x
      double precision, intent(in)                 :: sigma
      
      ERRORFUNCTION = SQRT(CST_PI/2.0d0)*sigma*
     &                  ERF(x/(sqrt(2.0d0)*sigma))

      return 
      end function ERRORFUNCTION   
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PowerLawRho( PQParam, Jc, Jk, rhok, err )
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: PQParam
      double precision, intent(in)                    :: Jc
      double precision, dimension(:), intent(in)      :: Jk
      double precision, dimension(:,:), intent(out)   :: rhok
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      double precision                          :: rho
      double precision                          :: Ec, n

      Ec     = PQParam(1)
      n      = PQParam(3)

! CALCUL DE LA RESISTIVITE SELON LA LOI DE PUISSANCE
      rho   = Ec/Jc*(NORM2(Jk(1:3))/Jc)**(n-1.0d0)        
              
      rhok(1,1:3) = (/ rho , 0.0d0 , 0.0d0 /)
      rhok(2,1:3) = (/ 0.0d0 , rho , 0.0d0 /)
      rhok(3,1:3) = (/ 0.0d0 , 0.0d0 , rho /)
         
      err = OK()

      return
      end subroutine PowerLawRho
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DPowerLawRho( PQParam, Jc, HVI, k, Jk, drhok, err )
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)         :: PQParam
      double precision, intent(in)                       :: Jc
      type(VectInterp), intent(in)                       :: HVI
      integer, intent(in)                                :: k
      double precision, dimension(:), intent(in)         :: Jk
      double precision, dimension(:,:,:), intent(out)    :: drhok
      integer, intent(out)                               :: err

! VARIABLE(S)
      integer                                   :: i, nbPhiH
      double precision                          :: invDu
      double precision, dimension(3)            :: JkdUn
      double precision                          :: rhoM, rhoP, drho
      double precision                          :: Ec, n

      Ec     = PQParam(1)
      n      = PQParam(3)

! INITIALISATION
      invDu  = 0.5d0/CST_DU
      
! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiH = getNbVI(HVI)

      do i = 1, nbPhiH
! ON SHIFT A DROITE DE dU 
         call ShiftBkVICurl(
     &      HVI, CST_DU, Jk(1:3), i, k, JkdUn(1:3), err )
         rhoP = Ec/Jc*(NORM2(JkdUn)/Jc)**(n-1.0d0)

! ON SHIFT A GAUCHE DE dU 
         call ShiftBkVICurl(
     &      HVI, -CST_DU, Jk(1:3), i, k, JkdUn(1:3), err )
         rhoM = Ec/Jc*(NORM2(JkdUn)/Jc)**(n-1.0d0)

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE
         drho = (rhoP - rhoM)*invDu          
         drhok(i,1,1:3) = (/ drho , 0.0d0 , 0.0d0 /)
         drhok(i,2,1:3) = (/ 0.0d0 , drho , 0.0d0 /)
         drhok(i,3,1:3) = (/ 0.0d0 , 0.0d0 , drho /)
      enddo 

      err = OK()
      return
      end subroutine DPowerLawRho
!======================================================================!
!
!======================================================================!
      subroutine PercolationRho( PQParam, Jc, Jk, rhok, err )
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)      :: PQParam
      double precision, intent(in)                    :: Jc
      double precision, dimension(:), intent(in)      :: Jk
      double precision, dimension(:,:), intent(out)   :: rhok
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      double precision                          :: rho
      double precision                          :: Ec, n, Jc0, JNorm

      Ec     = PQParam(1)
      n      = PQParam(3)
      Jc0    = PQParam(4)*Jc

! CALCUL DE LA RESISTIVITE SELON LA LOI DE PUISSANCE
      JNorm = NORM2(Jk(1:3))
      if( JNorm<Jc0 )then
         rho = 0.0d0
      else
         rho = Ec / JNorm * ((JNorm-Jc0)/(Jc-Jc0))**n
      endif
              
      rhok(1,1:3) = (/ rho , 0.0d0 , 0.0d0 /)
      rhok(2,1:3) = (/ 0.0d0 , rho , 0.0d0 /)
      rhok(3,1:3) = (/ 0.0d0 , 0.0d0 , rho /)
         
      err = OK()

      return
      end subroutine PercolationRho
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DPercolationRho( PQParam, Jc, HVI, k, Jk, drhok, err )
      implicit none 
! ARGUMENTS
      double precision, dimension(:), intent(in)         :: PQParam
      double precision, intent(in)                       :: Jc
      type(VectInterp), intent(in)                       :: HVI
      integer, intent(in)                                :: k
      double precision, dimension(:), intent(in)         :: Jk
      double precision, dimension(:,:,:), intent(out)    :: drhok
      integer, intent(out)                               :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: nbPhiH
      double precision                          :: invDu
      double precision, dimension(3)            :: JkdUn
      double precision                          :: rhoM, rhoP, drho
      double precision                          :: Ec, n, Jc0, JNorm

      Ec     = PQParam(1)
      n      = PQParam(3)
      Jc0    = PQParam(4)*Jc

! INITIALISATION
      invDu  = 0.5d0/CST_DU
      
! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiH = getNbVI(HVI)

      do i = 1, nbPhiH
! ON SHIFT A DROITE DE dU 
         call ShiftBkVICurl(
     &      HVI, CST_DU, Jk(1:3), i, k, JkdUn(1:3), err )
         JNorm = NORM2(JkdUn(1:3))
         if( JNorm<Jc0 )then
            rhoP = 0.0d0
         else
            rhoP = Ec * (JNorm/Jc0-1.0d0)**n / (JNorm*(Jc/Jc0-1.0d0)**n)
         endif

! ON SHIFT A GAUCHE DE dU 
         call ShiftBkVICurl(
     &      HVI, -CST_DU, Jk(1:3), i, k, JkdUn(1:3), err )
         JNorm = NORM2(JkdUn(1:3))
         if( JNorm<Jc0 )then
            rhoM = 0.0d0
         else
            rhoM = Ec * (JNorm/Jc0-1.0d0)**n / (JNorm*(Jc/Jc0-1.0d0)**n)
         endif

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE
         drho = (rhoP - rhoM)*invDu          
         drhok(i,1,1:3) = (/ drho , 0.0d0 , 0.0d0 /)
         drhok(i,2,1:3) = (/ 0.0d0 , drho , 0.0d0 /)
         drhok(i,3,1:3) = (/ 0.0d0 , 0.0d0 , drho /)
      enddo 

      err = OK()
      return
      end subroutine DPercolationRho
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function JCBPOLY( Jsf, c, mu0, Hk )
      implicit none 
! ARGUMENT
      double precision, intent(in)                 :: Jsf
      double precision, dimension(5), intent(in)   :: c
      double precision, intent(in)                 :: mu0
      double precision, dimension(3), intent(in)   :: Hk

! VARIABLES(S)
      double precision                             :: BNorm 
      
      BNorm = mu0*NORM2(Hk(1:3))
      JCBPOLY = Jsf*( 1.0d0 + BNorm*( c(1) + BNorm*( c(2) + 
     &                BNorm*( c(3) +BNorm*( c(4) + BNorm*c(5) ) ) ) ) )
      if( JCBPOLY < 0.1d0*Jsf ) JCBPOLY = 0.1d0*Jsf

      return 
      end function JCBPOLY
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function JCBEXP( Jsf, beta, B0, mu0, Hk )
      implicit none 
! ARGUMENT
      double precision, intent(in)                 :: Jsf
      double precision, intent(in)                 :: beta
      double precision, intent(in)                 :: B0
      double precision, intent(in)                 :: mu0
      double precision, dimension(3), intent(in)   :: Hk

! VARIABLES(S)
      double precision                             :: BNorm 
      
      BNorm = mu0*NORM2(Hk(1:3))
      JCBEXP = Jsf*EXP(-(BNorm/B0)**beta)

      return 
      end function JCBEXP
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function JCBKIM( Jsf, beta, gamma, B0, mu0, Hk )
      implicit none 
! ARGUMENT
      double precision, intent(in)                 :: Jsf
      double precision, intent(in)                 :: beta
      double precision, intent(in)                 :: gamma
      double precision, intent(in)                 :: B0
      double precision, intent(in)                 :: mu0
      double precision, dimension(3), intent(in)   :: Hk

! VARIABLES(S)
      double precision                             :: BNorm   
      
      BNorm = mu0*NORM2(Hk(1:3))
      JCBKIM = Jsf/( 1.0d0 +(BNorm/B0)**beta)**gamma

      return 
      end function JCBKIM
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function NORM2(V)
      implicit none 
! ARGUMENT
      double precision, dimension(3)               :: V
      
      NORM2 = SQRT(V(1)*V(1) + V(2)*V(2) + V(3)*V(3))
      return 
      end function NORM2
!======================================================================!
! EXEMPLE D'UN NOUVEAU MODELE DE PERMEABILITE B(H) = mu(H)*H           !
!======================================================================!
!       subroutine NewModelMu( PQParam, Hk, muk, err )
!       implicit none 
! ! ARGUMENTS
!       double precision, dimension(:), intent(in)      :: PQParam
!       double precision, dimension(:), intent(in)      :: Hk
!       double precision, dimension(:,:), intent(out)   :: muk
!       integer, intent(out)                            :: err
      
! ! VARIABLE(S)
!       double precision                          :: normH
!       double precision                          :: mu
!       double precision                          :: mu0
!       double precision                          :: a
!       double precision                          :: b 

! ! INITIALISATION
!       mu0 = PQParam(1)
!       a   = PQParam(2)
!       b   = PQParam(3)

! ! CALCUL DE LA PERMEABILITE SUIVANT UNE LOI NORMALE
!       mu = mu0*NEWMODEL(Hk(1:3), a, b )   
!       muk(1,1:3) = (/ mu , 0.0d0 , 0.0d0 /)
!       muk(2,1:3) = (/ 0.0d0 , mu , 0.0d0 /)
!       muk(3,1:3) = (/ 0.0d0 , 0.0d0 , mu /) 

!       err = OK()

!       return
!       end subroutine NewModelMu
!======================================================================!
!                                                                      !
!======================================================================!
!       subroutine DNewModelMu( PQParam, HVI, k, Hk, dmuk, err )
!       implicit none 
! ! ARGUMENTS
!       double precision, dimension(:), intent(in)      :: PQParam
!       type(VectInterp), intent(in)                    :: HVI
!       integer, intent(in)                             :: k
!       double precision, dimension(:), intent(in)      :: Hk
!       double precision, dimension(:,:,:), intent(out) :: dmuk
!       integer, intent(out)                            :: err

! ! VARIABLE(S)
!       integer                                   :: i
!       integer                                   :: nbPhiH
!       double precision                          :: invDu
!       double precision, dimension(3)            :: HkdUn
!       double precision                          :: normH
!       double precision                          :: dmu
!       double precision                          :: muM
!       double precision                          :: muP
!       double precision                          :: mu0
!       double precision                          :: a
!       double precision                          :: b 

! ! INITIALISATION
!       invDu = 0.5d0/CST_DU
!       mu0   = PQParam(1)
!       a     = PQParam(2)
!       b     = PQParam(3)
      
! ! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
!       nbPhiH = getNbVI(HVI)

!       do i = 1, nbPhiH
! ! ON SHIFT A DROITE DE dU 
!          call ShiftBkVI( HVI, CST_DU, Hk(1:3), i, k, HkdUn(1:3), err )
!          muP = mu0*NEWMODEL(HkdUn(1:3), a, b )   

! ! ON SHIFT A GAUCHE DE dU 
!          call ShiftBkVI( HVI,-CST_DU, Hk(1:3), i, k, HkdUn(1:3), err )
!          muM = mu0*NEWMODEL(HkdUn(1:3), a, b )   

! ! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE           
!          dmu = (muP - muM)*invDu  
!          dmuk(i,1,1:3) = (/ dmu , 0.0d0 , 0.0d0 /)
!          dmuk(i,2,1:3) = (/ 0.0d0 , dmu , 0.0d0 /)
!          dmuk(i,3,1:3) = (/ 0.0d0 , 0.0d0 , dmu /)         
!       enddo 

!       return
!       end subroutine DNewModelMu   
!======================================================================!
!                                                                      !
!======================================================================!
!       subroutine GradNewModelMu( PQParam, Hk, GradMuk, err )
!       implicit none 
! ! ARGUMENTS
!       double precision, dimension(:), intent(in)         :: PQParam     
!       double precision, dimension(:,:), intent(in)       :: Hk
!       double precision, dimension(:,:,:,:), intent(out)  :: GradMuk
!       integer, intent(out)                               :: err
      
! ! VARIABLE(S)
!       double precision                          :: mu0
!       double precision                          :: a
!       double precision                          :: b 
!       double precision, dimension(3)            :: GradMu

! ! INITIALISATION
!       mu0 = PQParam(1)
!       a   = PQParam(2)
!       b   = PQParam(3)
      
! ! CALCUL DE LA PERMEABILITE SUIVANT UNE LOI NORMALE
!       GradMu = mu0*GRADNEWMODEL(Hk(1:3), a, b)
         
!       GradMuk(1:3,1,1) = GradMu    
!       GradMuk(1:3,2,1) = (/0.0d0  , 0.0d0  , 0.0d0  /)
!       GradMuk(1:3,3,1) = (/0.0d0  , 0.0d0  , 0.0d0  /)           
     
!       GradMuk(1:3,1,2) = (/0.0d0  , 0.0d0  , 0.0d0  /)
!       GradMuk(1:3,2,2) = GradMu
!       GradMuk(1:3,3,2) = (/0.0d0  , 0.0d0  , 0.0d0  /)
         
!       GradMuk(1:3,1,3) = (/0.0d0  , 0.0d0  , 0.0d0  /)
!       GradMuk(1:3,2,3) = (/0.0d0  , 0.0d0  , 0.0d0  /)
!       GradMuk(1:3,3,3) = GradMu

!       err = OK()

!       return
!       end subroutine GradNormalMu   
!======================================================================!
!                                                                      !
!======================================================================!
!       subroutine DGradNewModelMu( PQParam, HVI, k, Hk, DGradMuk, err )
!       implicit none 
! ! ARGUMENTS
!       double precision, dimension(:), intent(in)         :: PQParam 
!       type(VectInterp), intent(in)                       :: HVI
!       integer, intent(in)                                :: k
!       double precision, dimension(:), intent(in)         :: Hk
!       double precision, dimension(:,:,:,:), intent(out)  :: DGradMuk
!       integer, intent(out)                               :: err
      

! ! VARIABLE(S)
!       integer                                   :: i 
!       integer                                   :: nbPhiH
!       double precision, dimension(3)            :: HkdUn
!       double precision, dimension(3)            :: GradMuP
!       double precision, dimension(3)            :: GradMuM
!       double precision, dimension(3)            :: DGradMu
!       double precision                          :: invDu
!       double precision                          :: mu0
!       double precision                          :: a
!       double precision                          :: b 

! ! INITIALISATION
!       invDu = 0.5d0/CST_DU
!       mu0   = PQParam(1)
!       a     = PQParam(2)
!       b     = PQParam(3)
      
! ! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
!       nbPhiH = getNbVI(HVI)

!       do i = 1, nbPhiH
! ! ON SHIFT A DROITE DE dU 
!          call ShiftBkVI( HVI, CST_DU, Hk(1:3), i, k, HkdUn(1:3), err )
!          GradMuP = mu0*GRADNEWMODEL(HkdUn(1:3), a, b)

! ! ON SHIFT A GAUCHE DE dU 
!          call ShiftBkVI( HVI,-CST_DU, Hk(1:3), i, k, HkdUn(1:3), err )
!          GradMuM = mu0*GRADNEWMODEL(HkdUn(1:3), a, b)

! ! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE
!          DGradMu = (GradMuP - GradMuM)*invDu
         
!          DGradMuk(1:3,i,1,1) = DGradMu
!          DGradMuk(1:3,i,2,1) = (/0.0d0  , 0.0d0  , 0.0d0  /)
!          DGradMuk(1:3,i,3,1) = (/0.0d0  , 0.0d0  , 0.0d0  /)
            
!          DGradMuk(1:3,i,1,2) = (/0.0d0  , 0.0d0  , 0.0d0  /)
!          DGradMuk(1:3,i,2,2) = DGradMu
!          DGradMuk(1:3,i,3,2) = (/0.0d0  , 0.0d0  , 0.0d0  /)            
            
!          DGradMuk(1:3,i,1,3) = (/0.0d0  , 0.0d0  , 0.0d0  /)
!          DGradMuk(1:3,i,2,3) = (/0.0d0  , 0.0d0  , 0.0d0  /)
!          DGradMuk(1:3,i,3,3) = DGradMu
!       enddo 

!       return
!       end subroutine DGradNewModelMu
!======================================================================!
!                                                                      !
!======================================================================!
!       subroutine NewModelB( PQParam, Hk, Bk, err )
!       implicit none 
! ! ARGUMENTS
!       double precision, dimension(:), intent(in)      :: PQParam      
!       double precision, dimension(:), intent(in)      :: Hk
!       double precision, dimension(:), intent(out)     :: Bk
!       integer, intent(out)                            :: err
      
! ! VARIABLE(S)
!       double precision                          :: mu0
!       double precision                          :: a 
!       double precision                          :: b  

! ! INITIALISATION
!       mu0 = PQParam(1)
!       a   = PQParam(2)
!       b   = PQParam(3)

! ! CALCUL DE LA DENSITE DE FLUX MAGNETIQUE SUIVANT UNE LOI NORMALE
!       Bk(1:3) = = mu0*NEWMODEL(Hk(1:3), a, b )*HK(1:3)
      
!       err = OK()

!       return
!       end subroutine NewModelB   
!======================================================================!
!                                                                      !
!======================================================================!
      end module MX3DPhysicsMod