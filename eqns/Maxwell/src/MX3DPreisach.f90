      module MX3DPreisachMod
      use ErrorMod
      use MeshMod
      use ConstantMod
      implicit none

!======================================================================!
! Maxime Tousignant
! mars 2015
! maxime.tousignant@polymtl.ca
!======================================================================!

! POUR USER DEFINE :
!
! PQType       = 'PREISACH'
!
! PQParam(1)   : mu0
! PQParam(2)   : numero pour choisir le data sur lequel le modele se base
! PQParam(3:5) : vecteur qui donne l'orientation de la saturation initiale
!                (/ 0.0d0, 0.0d0, 0.0d0 /) si initialement demagnetise
! PQParam(6)   : Hsat
! PQParam(7)   : Bsat
! Seulement si le modele se base sur l'equation analytique (i.e. si PQParam(2) = 1)
! PQParam(8)   : facteur de forme en 0 (doux) et 1 (dur)

!======================================================================!

! DEFAULT_SIZE DOIT ETRE UNE PUISSANCE DE 2
      integer, parameter, private                   :: DEFAULT_SIZE = 8
! N0 = (N+1)/2  CORRESPOND A LA POSITION DE L'INDICE 0
      integer, parameter, private                   :: N0 = 128

!======================================================================!
! DONNEES POUR LA QUADRADURE D'INTEGRATION SUR LA SURFACE D'UNE SPHERE !
!======================================================================!
! NOMBRE D'ORIENTATIONS      
      integer, parameter, private                   :: nSphQuad = 21
! VECTEUR UNITAIRES DE CHACUNE DES ORIENTATIONS      
      double precision, dimension(nSphQuad,3), parameter, private   :: 
     &  SphCoord = RESHAPE( (/
     &  1.000000000000000d0, 0.000000000000000d0, 0.000000000000000d0,
     &  0.707106781186547d0, 0.707106781186547d0, 0.707106781186547d0,
     &  0.707106781186547d0, 0.000000000000000d0, 0.000000000000000d0,
     &  0.387907304067000d0, 0.387907304067000d0, 0.387907304067000d0,
     &  0.387907304067000d0, 0.387907304067000d0, 0.387907304067000d0,
     &  0.387907304067000d0, 0.387907304067000d0, 0.836095596749000d0,
     &  0.836095596749000d0, 0.836095596749000d0, 0.836095596749000d0,

     &  0.000000000000000d0, 1.000000000000000d0, 0.000000000000000d0,
     &  0.707106781186547d0,-0.707106781186547d0, 0.000000000000000d0,
     &  0.000000000000000d0, 0.707106781186547d0, 0.707106781186547d0,
     &  0.387907304067000d0, 0.387907304067000d0,-0.387907304067000d0,
     & -0.387907304067000d0, 0.836095596749000d0, 0.836095596749000d0,
     & -0.836095596749000d0,-0.836095596749000d0, 0.387907304067000d0,
     &  0.387907304067000d0,-0.387907304067000d0,-0.387907304067000d0,

     &  0.000000000000000d0, 0.000000000000000d0, 1.000000000000000d0,
     &  0.000000000000000d0, 0.000000000000000d0, 0.707106781186547d0,
     & -0.707106781186547d0, 0.707106781186547d0,-0.707106781186547d0,
     &  0.836095596749000d0,-0.836095596749000d0, 0.836095596749000d0,
     & -0.836095596749000d0, 0.387907304067000d0,-0.387907304067000d0,
     &  0.387907304067000d0,-0.387907304067000d0, 0.387907304067000d0,
     & -0.387907304067000d0, 0.387907304067000d0,-0.387907304067000d0
     &  /) , (/ nSphQuad,3 /) )
! POIDS DE LA QUADRATURE
      double precision, dimension(nSphQuad), parameter         :: 
     &  SphWeight = (/
     &  0.159128546455899d0, 0.159128546455899d0, 0.159128546455899d0,
     &  0.119580885787274d0, 0.119580885787274d0, 0.119580885787274d0,
     &  0.119580885787274d0, 0.119580885787274d0, 0.119580885787274d0,
     &  0.150427420492293d0, 0.150427420492293d0, 0.150427420492293d0, 
     &  0.150427420492293d0, 0.150427420492293d0, 0.150427420492293d0,
     &  0.150427420492293d0, 0.150427420492293d0, 0.150427420492293d0,
     &  0.150427420492293d0, 0.150427420492293d0, 0.150427420492293d0
     &  /)
! TENSEURS DEFINIS COMME :
! SphTensor(i,:,:) = SphWeight(i) * SphCoord(i,:) ⊗ SphCoord(i,:)
      double precision, dimension(nSphQuad,3), parameter     ::
     & SphTensorDiag = RESHAPE( (/
     &  0.159128546455899d0, 0.000000000000000d0, 0.000000000000000d0,
     &  0.059790442893714d0, 0.059790442893714d0, 0.059790442893714d0,
     &  0.059790442893714d0, 0.000000000000000d0, 0.000000000000000d0,
     &  0.022635126331314d0, 0.022635126331314d0, 0.022635126331314d0,
     &  0.022635126331314d0, 0.022635126331314d0, 0.022635126331314d0,
     &  0.022635126331314d0, 0.022635126331314d0, 0.105157167829684d0,
     &  0.105157167829684d0, 0.105157167829684d0, 0.105157167829684d0,

     &  0.000000000000000d0, 0.159128546455899d0, 0.000000000000000d0,
     &  0.059790442893714d0, 0.059790442893714d0, 0.000000000000000d0,
     &  0.000000000000000d0, 0.059790442893714d0, 0.059790442893714d0,
     &  0.022635126331314d0, 0.022635126331314d0, 0.022635126331314d0,
     &  0.022635126331314d0, 0.105157167829684d0, 0.105157167829684d0,
     &  0.105157167829684d0, 0.105157167829684d0, 0.022635126331314d0,
     &  0.022635126331314d0, 0.022635126331314d0, 0.022635126331314d0,

     &  0.000000000000000d0, 0.000000000000000d0, 0.159128546455899d0,
     &  0.000000000000000d0, 0.000000000000000d0, 0.059790442893714d0,
     &  0.059790442893714d0, 0.059790442893714d0, 0.059790442893714d0,
     &  0.105157167829684d0, 0.105157167829684d0, 0.105157167829684d0,
     &  0.105157167829684d0, 0.022635126331314d0, 0.022635126331314d0,
     &  0.022635126331314d0, 0.022635126331314d0, 0.022635126331314d0,
     &  0.022635126331314d0, 0.022635126331314d0, 0.022635126331314d0
     &  /) , (/ nSphQuad,3 /) )
      
!======================================================================!
! STRUCTURE DE DONNE CONTENANT L'INFORMATION DU MATERIAU               !
!======================================================================!
      type  :: AlphaBeta
        private
        double precision, dimension(16)             :: Param
        double precision, dimension(-N0+1:N0-1)     :: alpha
        double precision                            :: da
        double precision, dimension(-N0+1:N0-1,-N0+1:N0-1)  :: F
        double precision, dimension(-N0+1:N0-1,-N0+1:N0-1)  :: dFp
        double precision, dimension(-N0+1:N0-1,-N0+1:N0-1)  :: dFm
        double precision                            :: dble2int
        logical                                     :: init = .false.
      end type AlphaBeta
!======================================================================!
! POINTEUR VERS UN TYPE ALPHA BETA + PARAMETRES DU MATERIAU            !
!======================================================================!
      type :: ABpointer
        type(AlphaBeta), pointer                    :: AB => NULL()
      end type ABpointer
!======================================================================!
! STRUCTURE DE DONNEE CONTENANT L'HISTORIQUE                           !
!======================================================================!
      type :: PreisachHistory
        private
        double precision, dimension(3)              :: prevH
        double precision, dimension(nSphQuad)       :: lastMax
        double precision, dimension(nSphQuad)       :: lastMin
        integer(kind=2), dimension(nSphQuad)        :: nExtrema
        integer(kind=1), dimension(:,:), allocatable    :: prevMax
        integer(kind=1), dimension(:,:), allocatable    :: prevMin
        logical                                     :: init = .false.
      end type PreisachHistory
!======================================================================!
! POINTEUR VERS UN TYPE PREISACH HISTORY                               !
!======================================================================!
      type :: PHpointer
        type(PreisachHistory), pointer              :: PH => NULL()
      end type PHpointer
!======================================================================!
! STRUCTURE DE DONNEE GLOBALE DU MODELE DE PREISACH                    !
!======================================================================!
      type :: PreisachData
        type(PHpointer),dimension(:,:), allocatable   :: GlobalPH
        type(ABpointer),dimension(:), allocatable     :: GlobalAB
        logical, dimension(:), allocatable            :: usePreisach
      end type PreisachData
!======================================================================!
! FONCTIONS PRIVES                                                     !
!======================================================================!
      private                                       :: reSize
      private                                       :: getIndex
      private                                       :: interpF

      contains
!======================================================================!
! ALLOCATION DU VECTEUR GLOBAL ALPHA-BETA                              !
!======================================================================!
      subroutine MX3DPreisachInitialize(PRD, nbMaterial, err)
      implicit none

! ARGUMENTS
      type(PreisachData), intent(inout)             :: PRD
      integer, intent(in)                           :: nbMaterial
      integer, intent(inout)                        :: err

! ALLOCATION DES MATRICES DE POINTEURS
      allocate(PRD%GlobalAB(nbMaterial), stat=err)
      if(err==0) allocate(PRD%usePreisach(nbMaterial), stat=err)
      if(err/=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'MX3DPreisachInitialize')
         return
      endif

      PRD%usePreisach = .false.

      return
      end subroutine MX3DPreisachInitialize
!======================================================================!
! INITIALISATION DES PROPRIETES DES MATERIAUX                          !
!======================================================================!
      subroutine InitializeGlobalAB(PRD, material, PQType, PQParam, err)
      implicit none

! ARGUMENTS
      type(PreisachData), intent(inout)             :: PRD
      integer, intent(in)                           :: material
      character(len=*), intent(in)                  :: PQType
      double precision, dimension(:), intent(in)    :: PQParam
      integer, intent(inout)                        :: err

      if( trim(PQtype)=='PREISACH' )then
         PRD%usePreisach(material) = .true.

         allocate( PRD%GlobalAB(material)%AB, stat=err )
         if(err /= 0)then
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'InitializeGlobalAB', 
     &                           'memoire insuffisante')
            return
         endif

         call InitAlphaBeta(PRD%GlobalAB(material)%AB, PQParam, err)
         
      endif

      return
      end subroutine InitializeGlobalAB
!======================================================================!
! INITIALISATION DU DOMAINE ALPHA-BETA                                 !
!======================================================================!
      subroutine InitAlphaBeta( AB, PQParam, err )
      implicit none
! ARGUMENT
      type(AlphaBeta), intent(inout)                :: AB
      double precision, dimension(:), intent(in)    :: PQParam
      integer, intent(inout)                        :: err
      
! VARIABLES
      double precision, dimension(-N0+1:N0-1)       :: x
      double precision                              :: dx
      double precision                              :: p
      integer                                       :: i
      integer                                       :: j

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''    

! COPIE DES PARAMETRES DU MATERIAU
      AB%Param = PQParam

      dx = 1.0d0/DBLE(N0-1)
      do i = -N0+1, N0-1
        x(i) = DBLE(i)*dx
      enddo

! CHOIX DES DONNEES
      select case( NINT(PQParam(2)) )
      case(1)

! FACTEUR DE FORME
        if( PQParam(8) > 1.0d0 )then
          p = 2.5d0
        elseif( PQParam(8) < 0.0d0 )then
          p = 0.5d0
        else
          p = 2.0d0*PQParam(8)**2.0d0 + 0.5d0
        endif

        do i = -N0+1, N0-1
            do j = -N0+1, N0-1
              if( i >= j )then
                AB%F(i,j) = 6.25d-2*( x(i)**3.0d0 - 3.0d0*x(i) -
     &                                x(j)**3.0d0 + 3.0d0*x(j) )**2.0d0
                AB%F(i,j) = AB%F(i,j)**p
              endif
            enddo
        enddo

        err = OK()

!      case(2)
!         read ... 
!         set AB%Param(6)
!         set AB%Alpha = 0.5d0*AB%Param(6)
!         set AB%F
!         
!         err = OK()

      case default
         message = 'Le numero dans PQParam(2) ne correspond a&
     & aucun materiau'
         err = FAILURE()
         call WriteErrMessage(err, 'InitAlphaBeta', message)
         return

      end select

! MISE A L'ECHELLE DE H
      AB%alpha = 0.42d0*PQParam(6)*x
      AB%da = AB%alpha(1)-AB%alpha(0)

! MISE A L'ECHELLE DE B
      AB%F = 0.66d0*AB%F*PQParam(7)/PQParam(1)

! DERIVEE DE F
! Note : La derivee est multipliee par un facteur 2 qui provient de la
!        sommation des termes dans le modele de Preisach
      do i = -N0+1, N0-1
         do j = -N0+1, N0-1
            if( i==N0-1 .and. j==-N0+1 )then
               AB%dFp(i,j) = 0.0d0
               AB%dFm(i,j) = 0.0d0
            elseif( i==-N0+1 .and. j==-N0+1 )then
              AB%dFp(i,j) = 2.0d0*AB%F(i+1,j)/AB%da
              AB%dFm(i,j) = 0.0d0
            elseif( i==N0-1 .and. j==N0-1 )then
              AB%dFp(i,j) = 0.0d0
              AB%dFm(i,j) = 2.0d0*AB%F(i,j-1)/AB%da
            elseif( i == N0-1 )then
               AB%dFp(i,j) = 0.0d0
               AB%dFm(i,j) = ( AB%F(i,j-1)-AB%F(i,j+1) )/AB%da
            elseif( j == -N0+1 )then
               AB%dFp(i,j) = ( AB%F(i+1,j)-AB%F(i-1,j) )/AB%da
               AB%dFm(i,j) = 0.0d0
            elseif( i==j )then
               AB%dFp(i,j) = ( AB%F(i+1,j)-AB%F(i,j-1) )/AB%da
               AB%dFm(i,j) = ( AB%F(i,j-1)-AB%F(i+1,j) )/AB%da
            elseif( i>j )then
               AB%dFp(i,j) = ( AB%F(i+1,j)-AB%F(i-1,j) )/AB%da
               AB%dFm(i,j) = ( AB%F(i,j-1)-AB%F(i,j+1) )/AB%da
            endif
         enddo
      enddo 

! COEFFICIENTS D'INTERPOLATION
      AB%dble2int = 2.0d0*DBLE(N0-1)/(AB%alpha(N0-1)-AB%alpha(-N0+1))

! MISE A JOUR DU STATUT DE L'INITIALISATION
      AB%init = .true.

      return
      end subroutine InitAlphaBeta
!======================================================================!
!                                                                      !
!======================================================================!
      function isAlphaBetaInitialized( AB )
      implicit none
      logical                           :: isAlphaBetaInitialized
! ARGUMENT
      type(AlphaBeta), intent(inout)                :: AB

      isAlphaBetaInitialized = AB%init    

      return
      end function isAlphaBetaInitialized
!======================================================================!
! INITIALISATION DE L'HISTORIQUE                                       !
!======================================================================!
      subroutine InitializeGlobalPH(PRD, MD, nbElement, nbQuad, err)
      implicit none

! ARGUMENTS
      type(PreisachData), intent(inout)             :: PRD
      type(MeshData), intent(inout)                 :: MD
      integer, intent(in)                           :: nbElement
      integer, intent(in)                           :: nbQuad
      integer, intent(inout)                        :: err

! VARIABLES
      integer                                       :: e
      integer                                       :: k
      integer                                       :: material
      double precision, dimension(3)                :: InitialState

! VERIFICATION DE L'UTILISATION DU MODELE DE PREISACH
      if(.not. any(PRD%usePreisach) )then
         err = OK()
         return
      endif    

! ALLOCATION DE LA MATRICE DE POINTEURS
      allocate(PRD%GlobalPH(nbElement,nbQuad), stat=err)
      if(err/=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'InitializeGlobalPH')
         return
      endif

      do e = 1, nbElement
         material = getMeshElTag(MD,e,err)
         
         if( PRD%usePreisach(material) )then
            InitialState = PRD%GlobalAB(material)%AB%Param(3:5)

            do k = 1, nbQuad
               allocate( PRD%GlobalPH(e,k)%PH, stat=err )
               if(err /= 0)then
                  err = MEMORY_ERR()
                  call WriteErrMessage(err, 'InitializeGlobalPH',
     &                                 'memoire insuffisante')
                  return
               endif
               
               call InitPreisachHistory( PRD%GlobalAB(material)%AB,
     &              PRD%GlobalPH(e,k)%PH, InitialState, err)
            enddo

         endif

      enddo

      return
      end subroutine InitializeGlobalPH
!======================================================================!
! INITIALISATION DE L'HISTORIQUE                                       !
!======================================================================!
      subroutine InitPreisachHistory(AB, PH, InitialState, err)
      implicit none

! ARGUMENTS
      type(AlphaBeta),intent(inout)                 :: AB
      type(PreisachHistory), intent(inout)          :: PH
      double precision, dimension(3), intent(in)    :: InitialState
      integer, intent(out)                          :: err

! VARIABLES
      integer                                       :: i
      integer                                       :: j
      integer                                       :: pas
      integer                                       :: offset
      double precision                              :: proj
      double precision, dimension(3)                :: M 
      double precision, dimension(3,3)              :: mu    
      
! INITIALISATION DE LA VALEUR DE CHAMP PRECEDENTE     
      PH%prevH(1:3) = 0.0d0

! ALLOCATION DE LA MEMOIRE
      allocate(PH%prevMax(nSphQuad,17), stat=err)
      if(err==0) allocate(PH%prevMin(nSphQuad,17), stat=err)
      if(err /=0)then
        err = MEMORY_ERR()
        call WriteErrMessage(err, 'InitPreisachHistory')
        return
      endif
      
      PH%prevMax(1:nSphQuad,1) =  N0-1
      PH%prevMin(1:nSphQuad,1) = -N0+1

! CHANGEMENT AU STATUT DE L'INITIALISATION
      PH%init = .true.

! CAS DEMAGNETISE
      PH%nExtrema(1:nSphQuad) = 17
      pas = 8
      offset = 2
      do i = 1 , nSphQuad
          do j = 2 , 15
              PH%prevMax(i,j) = (17-j)*pas + offset
              PH%prevMin(i,j) = (j-1)*pas - N0 + offset
          enddo
      enddo
      PH%lastMax(1:nSphQuad) = AB%alpha( pas+offset )
      PH%lastMin(1:nSphQuad) = AB%alpha( 15*pas-N0+offset)

! CAS SATURE DANS LA DIRECTION DONNEE PAR InitialState      
      if( .not. all(InitialState == (/ 0.0d0, 0.0d0, 0.0d0 /)) )then
        do i = 1 , nSphQuad
            proj = InitialState(1)*SphCoord(i,1) + 
     &             InitialState(2)*SphCoord(i,2) +
     &             InitialState(3)*SphCoord(i,3)
            if ( proj > 0 ) then
                PH%nExtrema(i) = 3
                PH%lastMax(i) = AB%alpha(N0-1)
                PH%lastMin(i) = 0.0d0
            else if ( proj < 0 ) then
                PH%nExtrema(i) = 3
                PH%lastMax(i) = 0.0d0
                PH%lastMin(i) = AB%alpha(-N0+1)
            endif
        enddo
      endif
      
      return
      end subroutine InitPreisachHistory
!======================================================================!
!                                                                      !
!======================================================================!
      function isPreisachHistInitialized( PH )
      implicit none
      logical                           :: isPreisachHistInitialized
! ARGUMENTS
      type(PreisachHistory), intent(inout)          :: PH

      isPreisachHistInitialized = PH%init
      
      return
      end function isPreisachHistInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPreisachFinalize( PRD, err)
      implicit none
! ARGUMENT
      type(PreisachData), intent(inout)             :: PRD
      integer, intent(inout)                        :: err

! VARIABLES
      integer                                       :: i
      integer                                       :: k
      integer                                       :: nbMaterial
      integer                                       :: nbElement
      integer                                       :: nbQuad

! FINALISATION DE PREISACH HISTORY
      if( any(PRD%usePreisach) )then
         nbElement = size(PRD%GlobalPH,1)
         nbQuad    = size(PRD%GlobalPH,2)
         do i = 1, nbElement
            do k = 1, nbQuad
               if( associated(PRD%GlobalPH(i,k)%PH) )then
                  deallocate(PRD%GlobalPH(i,k)%PH%prevMin)
                  deallocate(PRD%GlobalPH(i,k)%PH%prevMax)
                  deallocate(PRD%GlobalPH(i,k)%PH)
                  nullify(PRD%GlobalPH(i,k)%PH)
               endif
            enddo
         enddo

         deallocate(PRD%GlobalPH)
      endif

    ! FINALISATION DE ALPHA BETA
      nbMaterial = size(PRD%GlobalAB,1)
      do i = 1, nbMaterial
         if( associated(PRD%GlobalAB(i)%AB) )then
            deallocate(PRD%GlobalAB(i)%AB)
            nullify(PRD%GlobalAB(i)%AB)
            PRD%usePreisach(i) = .false.
         endif
      enddo
      deallocate(PRD%GlobalAB)
      deallocate(PRD%usePreisach)

      err = OK()

      return
      end subroutine MXPreisachFinalize
!======================================================================!
! ALGORITHME PRINCIPAL DU MODELE DE PREISACH                           !
!======================================================================!
      subroutine MXPreisach( AB, PH, updateHistory, H, mu, calculateM,
     &                        M, err )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)                :: AB
      type(PreisachHistory), intent(inout)          :: PH
      logical, intent(in)                           :: updateHistory
      double precision, dimension(3), intent(in)    :: H
      double precision, dimension(3,3), intent(out) :: mu
      logical, intent(in)                           :: calculateM
      double precision, dimension(3), intent(out)   :: M               
      integer, intent(out)                          :: err

! VARIABLES
      type(PreisachHistory)                         :: PHoriginal
      integer                                       :: i
      integer                                       :: j
      double precision                              :: indH
      double precision                              :: Hi
      double precision                              :: prevHi
      double precision                              :: dMidH
      double precision                              :: Mi

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      
! VERIFICATION DE L'INITIALISATION
      if( .not. isAlphaBetaInitialized(AB) )then
        message = 'AB non initialise'
         err = FAILURE()
         call WriteErrMessage(err, 'MXPreisach', message)
         return
      endif

      if( .not. isPreisachHistInitialized(PH) )then
        message = 'PH non initialise'
         err = FAILURE()
         call WriteErrMessage(err, 'MXPreisach')
        return
      endif

! COPIE TEMPORAIRE DE L'HISTORIQUE
      PHoriginal = PH

! INITIALISATION DE LA MAGNETISATION ET DE LA PERMEABILITE
      M = (/ 0.0d0 , 0.0d0 , 0.0d0 /)
      mu(1,1:3) = (/ 1.0d0 , 0.0d0 , 0.0d0 /)
      mu(2,1:3) = (/ 0.0d0 , 1.0d0 , 0.0d0 /)
      mu(3,1:3) = (/ 0.0d0 , 0.0d0 , 1.0d0 /)

      do i = 1, nSphQuad

! PROJECTION DU CHAMP DANS L'ORIENTATION CONSIDEREE
      Hi = SphCoord(i,1)*H(1) + SphCoord(i,2)*H(2) + SphCoord(i,3)*H(3)
      prevHi = SphCoord(i,1)*PH%prevH(1) + SphCoord(i,2)*PH%prevH(2) +
     &         SphCoord(i,3)*PH%prevH(3)

! CALCUL DES EXTREMA
      if( Hi > AB%alpha( N0-1 ) ) Hi = AB%alpha( N0-1 )
      if( Hi < AB%alpha(-N0+1 ) ) Hi = AB%alpha(-N0+1 )
      indH = getIndex( AB, Hi )

! CHAMP CROISSANT
      if( Hi > prevHi )then
         do j = PH%nExtrema(i)-1, 0, -1
! SATURATION
            if( j == 0 )then
                PH%nExtrema(i) = 2
                PH%lastMax(i) = AB%alpha( N0-1 )
                PH%lastMin(i) = AB%alpha(-N0+1 )
! CHANGEMENT DE DERIVEE, CREATION D'UN NOUVEL EXTREMUM
            else if( j==PH%nExtrema(i)-1 )then
               if( Hi<PH%lastMax(i) )then
                  PH%nExtrema(i) = j+2
                  PH%prevMax(i,j) = NINT( getIndex(AB,PH%lastMax(i)) )
                  PH%prevMin(i,j) = NINT( getIndex(AB,PH%lastMin(i)) )
                  PH%lastMax(i) = Hi
                  exit
               endif
! WIPE-OUT
            else if( indH < DBLE(PH%prevMax(i,j)) )then
               PH%nExtrema(i) = j+2
               PH%lastMax(i) = Hi
               PH%lastMin(i) = AB%alpha( PH%prevMin(i,j) )
               exit
            endif
         enddo
! AJOUT DE LA CONTRIBUTION DE LA DERIVEE
         dMidH = interpF( AB, PH%lastMax(i), PH%lastMin(i), AB%dFp )
         mu(1,1) = mu(1,1) + dMidH*SphTensorDiag(i,1)
         mu(2,2) = mu(2,2) + dMidH*SphTensorDiag(i,2)
         mu(3,3) = mu(3,3) + dMidH*SphTensorDiag(i,3)    


! CHAMP DECROISSANT
      else if( Hi < prevHi )then
         do j =  PH%nExtrema(i)-1, 0, -1
! SATURATION
            if( j == 0 )then
                PH%nExtrema(i) = 2
                PH%lastMax(i) = AB%alpha( N0-1 )
                PH%lastMin(i) = AB%alpha(-N0+1 )
! CHANGEMENT DE DERIVEE, CREATION D'UN NOUVEL EXTREMUM
            else if( j==PH%nExtrema(i)-1 )then
               if( Hi>PH%lastMin(i) )then
                  PH%nExtrema(i) = j+2
                  PH%prevMax(i,j) = NINT( getIndex(AB,PH%lastMax(i)) )
                  PH%prevMin(i,j) = NINT( getIndex(AB,PH%lastMin(i)) )
                  PH%lastMin(i) = Hi
                  exit
               endif
! WIPE-OUT
            else if( indH > DBLE(PH%prevMin(i,j)) )then
               PH%nExtrema(i) = j+2
               PH%lastMax(i) = AB%alpha( PH%prevMax(i,j) )
               PH%lastMin(i) = Hi
               exit
            endif
         enddo
! AJOUT DE LA CONTRIBUTION DE LA DERIVEE
         dMidH = interpF( AB, PH%lastMax(i), PH%lastMin(i), AB%dFm )
         mu(1,1) = mu(1,1) + dMidH*SphTensorDiag(i,1)
         mu(2,2) = mu(2,2) + dMidH*SphTensorDiag(i,2)
         mu(3,3) = mu(3,3) + dMidH*SphTensorDiag(i,3)  
      
      endif

! CALCUL DE LA CONTRIBUTION A LA MAGNETISATION
      if( calculateM )then
      Mi = -AB%F(N0-1,-N0+1)
      if( PH%nExtrema(i) == 2 )then
        Mi = Mi + 2.0d0*AB%F( NINT(indH), -N0+1 )

      else
        Mi = Mi + 2.0d0*( interpF( AB, Hi, PH%lastMin(i), AB%F  ) +
     &       interpF( AB, PH%lastMax(i),
     &       AB%alpha(PH%prevMin(i,PH%nExtrema(i)-2)), AB%F ) -
     &       interpF( AB, PH%lastMax(i), PH%lastMin(i), AB%F ) )

        do j = 2, PH%nExtrema(i)-2
          Mi = Mi + 2.0d0*( AB%F(PH%prevMax(i,j),PH%prevMin(i,j-1)) - 
     &         AB%F(PH%prevMax(i,j),PH%prevMin(i,j)) )
        enddo
      endif

! AJOUT DE LA CONTRIBUTION AU VECTEUR MAGNETISATION
      M = M + SphCoord(i,1:3)*Mi*SphWeight(i)
      endif

      enddo

! MISE A JOUR DE LA PRECEDENTE VALEUR DE CHAMP MAGNETIQUE
      PH%prevH = H

! MISE A L'ECHELLE DE LA PERMEABILITE
      mu = AB%Param(1)*mu


      err = OK()

! GESTION DE LA MEMOIRE
      if( updateHistory )then
         call reSize( PH%prevMax, MAXVAL(PH%nExtrema)-2, err )
         call reSize( PH%prevMin, MAXVAL(PH%nExtrema)-2, err )
      else
         PH = PHoriginal
      endif

      return
      end subroutine MXPreisach
!======================================================================!
! GESTION DYNAMIQUE DE LA MEMOIRE ATTRIBUEE POUR L'HISTORIQUE          !
!======================================================================!
      subroutine reSize( DynamicMatrix, jMax, err )
      implicit none

! ARGUMENTS
      integer(kind=1), dimension(:,:), allocatable, intent(inout)
     &                                              :: DynamicMatrix
      integer, intent(in)                           :: jMax
      integer, intent(out)                          :: err

! VARIABLES
      integer, dimension(2)                         :: currentSize
      integer(kind=1), dimension(:,:), allocatable  :: tempMatrix

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''      

      currentSize = shape(DynamicMatrix)

! CAS POUR LA TAILLE MINIMALE  
      if( jMax < DEFAULT_SIZE )then
        
        if( currentSize(2) == DEFAULT_SIZE )return ! OK
        
! RETOUR A LA TAILLE MINIMALE           
        allocate( tempMatrix(currentSize(1),DEFAULT_SIZE), stat=err )
        if(err /=0)then
           err = MEMORY_ERR()
           call WriteErrMessage(err, 'Preisach_reSize')
           return
        endif
        tempMatrix(1:currentSize(1),1:jMax) =
     &    DynamicMatrix(1:currentSize(1),1:jMax)
        deallocate( DynamicMatrix )
        
        allocate( DynamicMatrix(currentSize(1),DEFAULT_SIZE) )
        DynamicMatrix(1:currentSize(1),1:jMax) =
     &    tempMatrix(1:currentSize(1),1:jMax)
        deallocate( tempMatrix )

! CAS POUR TAILLE AGGRANDIE     
      else
        
        if( jMax < currentSize(2) )return ! OK
        
! LA MATRICE EST PLEINE, IL FAUT L'AGGRANDIR
        allocate( tempMatrix(currentSize(1),
     &            currentSize(2)+DEFAULT_SIZE), stat=err )
        if(err /=0)then
           err = MEMORY_ERR()
           call WriteErrMessage(err, 'Preisach_reSize')
           return
        endif
        tempMatrix(1:currentSize(1),1:jMax) =
     &    DynamicMatrix(1:currentSize(1),1:jMax)
        deallocate( DynamicMatrix )
        
        allocate( DynamicMatrix(currentSize(1),
     &            currentSize(2)+DEFAULT_SIZE), stat=err )
        if(err /=0)then
           err = MEMORY_ERR()
           call WriteErrMessage(err, 'Preisach_reSize')
           return
        endif
        DynamicMatrix(1:currentSize(1),1:jMax) =
     &    tempMatrix(1:currentSize(1),1:jMax)
        deallocate( tempMatrix )
      endif

      return
      end subroutine reSize
!======================================================================!
! CALCUL DE L'INDEX LE PLUS PRES                                       !
!======================================================================!
      function getIndex( AB, H )
      implicit none
      double precision                              :: getIndex
! ARGUMENTS
      type(AlphaBeta)                               :: AB
      double precision                              :: H  
      
      if( H >= AB%alpha(N0-1) )then
        getIndex = DBLE(N0-1)
      else if( H <= AB%alpha(-N0+1) )then
        getIndex = DBLE(-N0+1)
      else
        getIndex = AB%dble2int*H
      endif

      return
      end function getIndex
!======================================================================!
! INTERPOLATION 2D DANS LE PLAN ALPHA-BETA                             !
!======================================================================!
      function interpF( AB, Ha, Hb, F )
      implicit none
      double precision                              :: interpF
! ARGUMENTS
      type(AlphaBeta)                               :: AB
      double precision                              :: Ha
      double precision                              :: Hb
      double precision, dimension(-N0+1:N0-1,-N0+1:N0-1) :: F
       
! VARIABLES
      double precision, dimension(4,4), save        :: LagrCarre
      double precision, dimension(3,3), save        :: LagrTrian
      logical, save                                 :: init = .false.
      
      integer(kind=1), dimension(4)                 :: indHa
      integer(kind=1), dimension(4)                 :: indHb
      double precision                              :: xi
      double precision                              :: eta
      double precision                              :: xieta
      integer                                       :: i

! CORRECTION D'ARRONDIS
      if( Hb > Ha )then
         Hb = Ha
      endif

! INITIALISATION DES MATRICES
      if( .not. init )then
         LagrCarre(1,1:4) = (/ 0.25d0 , 0.25d0 , 0.25d0 , 0.25d0 /)
         LagrCarre(2,1:4) = (/ 0.25d0 ,-0.25d0 , 0.25d0 ,-0.25d0 /)
         LagrCarre(3,1:4) = (/ 0.25d0 ,-0.25d0 ,-0.25d0 , 0.25d0 /)
         LagrCarre(4,1:4) = (/ 0.25d0 , 0.25d0 ,-0.25d0 ,-0.25d0 /)

         LagrTrian(1,1:3) = (/ 0.5d0 , 0.5d0, 0.0d0 /)
         LagrTrian(2,1:3) = (/ 0.0d0 ,-0.5d0, 0.5d0 /)
         LagrTrian(3,1:3) = (/ 0.5d0 , 0.0d0,-0.5d0 /)

         init = .true.
      endif

! CALCUL DE LA VALEUR INTERPOLLEE
      interpF = 0.0d0

      indHa(1) = CEILING( getIndex(AB,Ha) )
      indHa(2) = indHa(1)
      indHa(3) = FLOOR( getIndex(AB,Ha) )
      indHa(4) = indHa(3)

      indHb(1) = CEILING( getIndex(AB,Hb) )
      indHb(2) = FLOOR( getIndex(AB,Hb) )
      indHb(3) = indHb(2)
      indHb(4) = indHb(1)

      xi  = 1.0d0 - 2.0d0*(AB%alpha(indHb(1))-Hb)/AB%da
      eta = 1.0d0 - 2.0d0*(AB%alpha(indHa(1))-Ha)/AB%da

! CAS DEGENEREES
      if( xi == 1.0d0 .and. eta == 1.0d0 )then
         interpF = F(indHa(1),indHb(1))
         return
      elseif( xi == 1.0d0 )then
         interpF = 0.5d0*( F(indHa(1),indHb(1))*(1.0d0+eta) +
     &                     F(indHa(4),indHb(4))*(1.0d0-eta) )
         return
      elseif( eta == 1.0d0 )then
         interpF = 0.5d0*( F(indHa(1),indHb(1))*(1.0d0+xi) +
     &                     F(indHa(2),indHb(2))*(1.0d0-xi) )
         return
      endif


      if( indHa(1) == indHb(1) )then
! TRIANGLE
        do i = 1,3
          interpF = interpF + F(indHa(i),indHb(i)) * ( LagrTrian(i,1)
     &              + LagrTrian(i,2)*xi + LagrTrian(i,3)*eta )
        enddo

      else
! CARRE
        xieta = xi*eta
        do i = 1,4
          interpF = interpF + F(indHa(i),indHb(i)) * (  LagrCarre(i,1)
     &              + LagrCarre(i,2)*xi + LagrCarre(i,3)*eta 
     &              + LagrCarre(i,4)*xieta )
        enddo
      endif

      return
      end function interpF
!======================================================================!
!                                                                      !
!======================================================================!
      end module MX3DPreisachMod