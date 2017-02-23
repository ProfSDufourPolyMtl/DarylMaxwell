!======================================================================!
! GESTION DE L'HISTORIQUE POUR L'HYSTERESIS
! Maxime Tousignant, Steven Dufour, Frederic Sirois
! Juillet 2016
!======================================================================!
      module MX3DHistoryMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use MX3DPreisachMod
      use ConstantMod
      implicit none
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!
 
!======================================================================!
! STRUCTURE DE DONNEES D'HISTORIQUE ELEMENTAIRE                        !
!======================================================================!
      type, private :: ElementHistory
      type(VectorPreisach),dimension(:),pointer    :: VP       => NULL()
!       type(LocalHistoryType),dimension(:),pointer  :: LH       => NULL()
      end type ElementHistory
!======================================================================!
! STRUCTURE DE DONNEES GLOBALE D'HISTORIQUE                            !
!======================================================================!
      type :: MXHistoryData
      private

! STRUCTURE D'HISORIQUE GLOBALE
      type(ElementHistory),dimension(:),allocatable   :: ElHist

! INFORMATIONS SUR LES MATERIAUX
      integer, dimension(:), allocatable           :: HistType
      logical, dimension(:), allocatable           :: recordHistory

! INFORMATIONS SUR LE MAILLAGE ET LA QUADRATURE
      integer                                      :: nbMaterial
      integer                                      :: nbElement
      integer                                      :: nbQuad3D

! STATUT DE L'INITIALISATION
      logical                                   :: INITIALIZED  =.false.

      end type MXHistoryData
!======================================================================!
! FONCTIONS PRIVES                                                     !
!======================================================================!

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
! INITIALISATION DE LA STRUCTURE GLOBALE D'HISTORIQUE                  !
!======================================================================!
      subroutine MXHistoryInitialize( HD, nbMaterial, nbElement,
     &                                nbQuad3D, err )
      implicit none

! ARGUMENTS
      type(MXHistoryData), intent(inout)           :: HD
      integer, intent(in)                          :: nbMaterial
      integer, intent(in)                          :: nbElement
      integer, intent(in)                          :: nbQuad3D
      integer, intent(inout)                       :: err

! GESTION DES ERREUR(S)
      character(len=CST_BUFFLEN)                   :: message  = ''
      character(len=CST_BUFFLEN)                   :: from     = ''

! INITIALISATION
      from = 'MXHistoryInitialize'

! COPIE DES PARAMETRES
      HD%nbMaterial = nbMaterial
      HD%nbElement  = nbElement
      HD%nbQuad3D   = nbQuad3D

! INITIALISATION DES INFORMATIONS DU MATERIAU
      allocate( HD%recordHistory(nbMaterial), stat=err )
      if(err==0) allocate( HD%HistType(nbMaterial), stat=err )
      if(err/=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, from, 'memoire insuffisante')
         return
      endif
      HD%recordHistory(1:nbMaterial) = .false.
      HD%HistType(1:nbMaterial)      = 0

! STRUCTURE D'HISTORIQUE PAR ELEMENT
      allocate( HD%ElHist(nbElement), stat=err )
      if(err/=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, from, 'memoire insuffisante')
         return
      endif

! STATUT DE L'INITIALISATION
      HD%INITIALIZED = .true.

      return
      end subroutine MXHistoryInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isMXHistoryInitialized( HD )
      implicit none
! ARGUMENTS
      type(MXHistoryData), intent(inout)           :: HD

      isMXHistoryInitialized = HD%INITIALIZED

      return
      end function isMXHistoryInitialized
!======================================================================!
! FINALISATION DE LA STRUCTURE GLOBALE D'HISTORIQUE                    !
!======================================================================!
      subroutine MXHistoryFinalize( HD, err )
      implicit none 
! ARGUMENTS
      type(MXHistoryData), intent(inout)           :: HD
      integer, intent(out)                         :: err

! VARIABLES 
      integer                                      :: e, k

! VERIFICATION
      if(.not. HD%INITIALIZED)then
         err = OK()
         return
      endif

! FINALISATION DE CHAQUE HISTORIQUE LOCAL
      do e = 1, HD%nbElement

   ! FINALISATION DE L'HISTORIQUE DE PREISACH
         if( associated(HD%ElHist(e)%VP) )then
            do k = 1, HD%nbQuad3D
               call FinalizeVectorPreisach( HD%ElHist(e)%VP(k), err )
            enddo
            deallocate(HD%ElHist(e)%VP)
            nullify(HD%ElHist(e)%VP)
         endif

   ! FINALISATION DE L'HISTORIQUE D'UN AUTRE MODEL
!          if( associated(HD%ElHist(e)%LH) )then
!             ...
!             deallocate(HD%ElHist(e)%LH)
!             nullify(HD%ElHist(e)%LH)
!          endif

      enddo

! DEALLOCATION
      deallocate(HD%HistType)
      deallocate(HD%recordHistory)
      deallocate(HD%ElHist)

      HD%nbMaterial = 0
      HD%nbElement  = 0
      HD%nbQuad3D   = 0
      
      HD%INITIALIZED = .false.

      err = OK()

      return
      end subroutine MXHistoryFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine startRecording( HD, material, HistType )
      implicit none
! ARGUMENTS
      type(MXHistoryData), intent(inout)           :: HD
      integer, intent(in)                          :: material
      integer, intent(in)                          :: HistType

      HD%HistType(material)      = HistType
      HD%recordHistory(material) = .true.

      return
      end subroutine startRecording
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isRecording( HD, material )
      implicit none
! ARGUMENTS
      type(MXHistoryData), intent(inout)           :: HD
      integer, intent(in)                          :: material

      isRecording = HD%recordHistory(material)

      return
      end function isRecording
!======================================================================!
!                                                                      !
!======================================================================!
      logical function useHistory( HD )
      implicit none
! ARGUMENTS
      type(MXHistoryData), intent(inout)           :: HD

      useHistory = any(HD%recordHistory)

      return
      end function useHistory
!======================================================================!
! INITIALISATION DE L'HISTORIQUE                                       !
!======================================================================!
      subroutine InitializeElHist( HD, material, e, err )
      implicit none
! ARGUMENTS
      type(MXHistoryData), intent(inout)           :: HD
      integer, intent(in)                          :: material
      integer, intent(in)                          :: e
      integer, intent(inout)                       :: err

! VARIABLES
      integer                                      :: k

! GESTION DES ERREURS 
      character(len=CST_BUFFLEN)                   :: from    = ''
      character(len=CST_BUFFLEN)                   :: message = ''

! INITIALISATION
      from = 'InitializeElHist'

! VERIFICATIONS
      if( .not. HD%INITIALIZED )then
         err     = FAILURE()
         message = 'Donnees de l''historique non initialisees'
         call WriteErrMessage( err, from, message )
         return 
      endif

! INITIALISATION DE L'HISTORIQUE AUX POINTS DE GAUSS
      select case(HD%HistType(material))

   ! MODELE DE PREISACH 3D
      case(MX_PREISACH)

      ! ALLOCATION
         allocate( HD%ElHist(e)%VP(HD%nbQuad3D), stat=err)
         if(err/=0)then
            err     = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage( err, from, message )
            return
         endif

      ! INITIALISATION
         do k = 1, HD%nbQuad3D
            call InitializeVectorPreisach( HD%ElHist(e)%VP(k),
     &         material, err )
            if(err/=0)then
               err     = FAILURE()
               message = 'Erreur lors de l''initialisation de l''&
     &historique de Preisach'
               call WriteErrMessage( err, from, message )
               return
            endif
         enddo

   ! OTHER HISTORY MODEL
!       case(MX_OTHERMODEL)

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage( err, from )
         return

      end select

      return
      end subroutine InitializeElHist
!======================================================================!
! MISE A JOUR DE L'HISTORIQUE                                          !
!======================================================================!
      subroutine UpdateElHist( HD, Hk, material, e, err )
      implicit none
! ARGUMENTS
      type(MXHistoryData), intent(inout)           :: HD
      double precision, dimension(:,:), intent(in) :: Hk
      integer, intent(in)                          :: material
      integer, intent(in)                          :: e
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: k

! GESTION DES ERREURS 
      character(len=CST_BUFFLEN)                   :: from    = ''
      character(len=CST_BUFFLEN)                   :: message = ''

! INITIALISATION
      from = 'UpdateElHist'

! VERIFICATIONS
      if( .not. HD%INITIALIZED )then
         err     = FAILURE()
         message = 'Donnees de l''historique non initialisees'
         call WriteErrMessage( err, from, message )
         return 
      endif

! MISE A JOUR DE L'HISTORIQUE AUX POINTS DE GAUSS
      select case(HD%HistType(material))

   ! MODELE DE PREISACH 3D
      case(MX_PREISACH)

         do k = 1, HD%nbQuad3D
            call UpdateVectorPreisach( HD%ElHist(e)%VP(k), Hk(1:3,k),
     &         err )
            if(err/=0)then
               err     = FAILURE()
               message = 'Erreur lors de la mise a jour de l''&
     &historique de Preisach'
               call WriteErrMessage( err, from, message )
               return
            endif
         enddo

   ! OTHER HISTORY MODEL
!       case(MX_OTHERMODEL)

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage( err, from )
         return

      end select

      return
      end subroutine UpdateElHist
!======================================================================!
! ECRITURE DE L'HISTORIQUE                                             !
!======================================================================!
      subroutine WriteElHist( HD, material, e, err )
      implicit none
! ARGUMENTS
      type(MXHistoryData), intent(inout)           :: HD
      integer, intent(in)                          :: material
      integer, intent(in)                          :: e
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: k

! GESTION DES ERREURS 
      character(len=CST_BUFFLEN)                   :: from    = ''
      character(len=CST_BUFFLEN)                   :: message = ''

! INITIALISATION
      from = 'WriteElHist'

! VERIFICATIONS
      if( .not. HD%INITIALIZED )then
         err     = FAILURE()
         message = 'Donnees de l''historique non initialisees'
         call WriteErrMessage( err, from, message )
         return 
      endif

! ECRITURE DE L'HISTORIQUE AUX POINTS DE GAUSS
      select case(HD%HistType(material))

   ! MODELE DE PREISACH 3D
      case(MX_PREISACH)

         do k = 1, HD%nbQuad3D
            call WriteVectorPreisach( HD%ElHist(e)%VP(k), err )
            if(err/=0)then
               err     = FAILURE()
               message = 'Erreur lors de l''ecriture de l''&
     &historique de Preisach'
               call WriteErrMessage( err, from, message )
               return
            endif
         enddo

   ! OTHER HISTORY MODEL
!       case(MX_OTHERMODEL)

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage( err, from )
         return

      end select

      return
      end subroutine WriteElHist
!======================================================================!
! LECTURE DE L'HISTORIQUE                                              !
!======================================================================!
      subroutine ReadElHist( HD, material, e, err )
      implicit none
! ARGUMENTS
      type(MXHistoryData), intent(inout)           :: HD
      integer, intent(in)                          :: material
      integer, intent(in)                          :: e
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: k

! GESTION DES ERREURS 
      character(len=CST_BUFFLEN)                   :: from    = ''
      character(len=CST_BUFFLEN)                   :: message = ''

! INITIALISATION
      from = 'ReadElHist'

! VERIFICATIONS
      if( .not. HD%INITIALIZED )then
         err     = FAILURE()
         message = 'Donnees de l''historique non initialisees'
         call WriteErrMessage( err, from, message )
         return 
      endif

! LECTURE DE L'HISTORIQUE AUX POINTS DE GAUSS
      select case(HD%HistType(material))

   ! MODELE DE PREISACH 3D
      case(MX_PREISACH)

         do k = 1, HD%nbQuad3D
            call ReadVectorPreisach( HD%ElHist(e)%VP(k), err )
            if(err/=0)then
               err     = FAILURE()
               message = 'Erreur lors de la lecture de l''&
     &historique de Preisach'
               call WriteErrMessage( err, from, message )
               return
            endif
         enddo

   ! OTHER HISTORY MODEL
!       case(MX_OTHERMODEL)

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage( err, from )
         return

      end select

      return
      end subroutine ReadElHist
!======================================================================!
! RECUPERATION DE L'HISTORIQUE DE PREISACH                             !
!======================================================================!
      subroutine getVectorPreisach( HD, VP, e, err)
      implicit none
! ARGUMENTS
      type(MXHistoryData), intent(inout)           :: HD
      type(VectorPreisach), dimension(:), pointer, intent(inout) :: VP
      integer, intent(in)                          :: e
      integer, intent(out)                         :: err

      VP => HD%ElHist(e)%VP

      return
      end subroutine getVectorPreisach
!======================================================================!
!                                                                      !
!======================================================================!
      end module MX3DHistoryMod