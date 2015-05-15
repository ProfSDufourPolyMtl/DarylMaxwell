      module MX3DPreisachMod
      use ErrorMod
      use MeshMod
      use VectorialInterpolationMod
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
! LEBEDEV ORDRE 11                                                     !
!======================================================================!
! NOMBRE D'ORIENTATIONS      
      integer, parameter, private                   :: nSphQuad = 25
! VECTEUR UNITAIRES DE CHACUNE DES ORIENTATIONS      
      double precision, dimension(nSphQuad,3), parameter, private :: 
     &  SphCoord = RESHAPE( (/

     &-9.522670168666455d-1,-1.666208811099151d-1, 2.557831319028984d-1,
     & 6.304723216157408d-2, 2.986847420017711d-1, 8.542204522083622d-1,
     &-4.924884780450168d-1,-7.911732200467880d-1,-5.555357102065910d-1,
     & 6.012694680252415d-1,-4.983137690314778d-1, 7.936666891480858d-1,
     &-3.059165479086335d-1, 4.682457708153991d-1,-1.059928464896372d-1,
     & 5.687219426117635d-1,-5.516674693272827d-3,-3.607120503267104d-1,
     & 5.149550823674192d-1,-5.928353493761715d-2, 2.135265669783259d-1,
     & 8.882413560797269d-1,-8.344744958353825d-1, 9.887175278760911d-1,
     &-7.339983240390181d-1,

     &-2.132007163556104d-1, 9.626956614234896d-1,-1.666208811099151d-1,
     & 5.629098754913197d-1,-7.985473853315166d-1, 3.293691736878332d-2,
     &-2.685744272089803d-1, 5.299729581225363d-1,-8.314843027002999d-1,
     & 5.827054796884472d-1, 3.365224977297817d-1,-5.289197188526260d-1,
     &-7.751027008112914d-1, 2.038318402537516d-1, 7.526697094710666d-2,
     &-3.766954863362000d-1,-5.052603556428450d-1, 7.562704693334229d-1,
     &-8.567466411297874d-1,-9.853115104364323d-1, 8.848353386400679d-1,
     & 4.328728813567611d-1, 4.717827343682610d-2,-1.476544452331905d-1,
     &-5.333490531531255d-1,

     & 2.184787933263880d-1, 2.132007163556104d-1, 9.522670168666455d-1,
     & 8.241101374155713d-1, 5.225987928378077d-1, 5.188666288201463d-1,
     & 8.278423014332327d-1, 3.052435085954249d-1, 3.732164017661382d-3,
     & 5.467443193684777d-1, 7.990218996469071d-1, 3.005613374098123d-1,
     & 5.528389176882417d-1, 8.597665258733106d-1, 9.915141953484438d-1,
     & 7.312016565666656d-1, 8.629493260417987d-1, 5.458404473500522d-1,
     & 2.839816995498408d-2, 1.601458394301172d-1, 4.140927778749192d-1,
     & 1.537802390931409d-1, 5.490232475185404d-1, 2.521536978649594d-2,
     & 4.204583782118954d-1

     &  /) , (/ nSphQuad,3 /) )
! POIDS DE LA QUADRATURE
      double precision, dimension(nSphQuad), parameter, private :: 
     &  SphWeight = (/

     & 2.539682539682540d-2, 2.539682539682540d-2, 2.539682539682540d-2,
     & 4.514991181657848d-2, 4.514991181657848d-2, 4.514991181657848d-2,
     & 4.514991181657848d-2, 4.514991181657848d-2, 4.514991181657848d-2,
     & 4.218750000000000d-2, 4.218750000000000d-2, 4.218750000000000d-2,
     & 4.218750000000000d-2, 4.034667107583774d-2, 4.034667107583774d-2,
     & 4.034667107583774d-2, 4.034667107583774d-2, 4.034667107583774d-2,
     & 4.034667107583774d-2, 4.034667107583774d-2, 4.034667107583774d-2,
     & 4.034667107583774d-2, 4.034667107583774d-2, 4.034667107583774d-2,
     & 4.034667107583774d-2

     &  /)
! TENSEURS DEFINIS COMME :
! SphTensor(i,:,:) = SphCoord(i,:) ⊗ SphCoord(i,:)
      double precision, dimension(nSphQuad,3,3), parameter, private ::
     & SphTensor = RESHAPE( (/

     & 9.068124714121001d-1, 2.776251802184447d-2, 6.542501056605553d-2,
     & 3.974953483235421d-3, 8.921257510466458d-2, 7.296925809710588d-1,
     & 2.425449010070970d-1, 6.259550641192033d-1, 3.086199253147414d-1,
     & 3.615249731793569d-1, 2.483166124063571d-1, 6.299068134632843d-1,
     & 9.358493428433529d-2, 2.192541018865072d-1, 1.123448350697580d-2,
     & 3.234446480080980d-1, 3.043369967139684d-5, 1.301131832508992d-1,
     & 2.651787368560354d-1, 3.514537514699673d-3, 4.559359480554950d-2,
     & 7.889727066503521d-1, 6.963476841997157d-1, 9.775623499294090d-1,
     & 5.387535396920874d-1,

     & 2.030240101577890d-1,-1.604051993470744d-1,-4.261881081071458d-2,
     & 3.548990960614399d-2,-2.385139197639330d-1, 2.813538844911155d-2,
     & 1.322698108979628d-1,-4.193004118155286d-1, 4.619192226262432d-1,
     & 3.503630137876658d-1,-1.676937942076145d-1,-4.197859620869001d-1,
     & 2.371167425068487d-1, 9.544339715633922d-2,-7.977760497336660d-3,
     &-2.142349887622066d-1, 2.787357017488912d-3,-2.727958715948025d-1,
     &-4.411860371509994d-1, 5.841274935339456d-2, 1.889358522009181d-1,
     & 3.844955951464681d-1,-3.936906594057928d-2,-1.459885380708758d-1,
     & 3.914773111421913d-1,

     &-2.080501487695439d-1,-3.552369121243690d-2, 2.435738399819808d-1,
     & 5.195786316034624d-2, 1.560922856091977d-1, 4.432264863065738d-1,
     &-4.077027950941368d-1,-2.415004895938218d-1,-2.073350388159000d-3,
     & 3.287406660525073d-1,-3.981636143517415d-1, 2.385455215479664d-1,
     &-1.691225732487321d-1, 4.025820396288261d-1,-1.050934118998638d-1,
     & 4.158504265635335d-1,-4.760610708551633d-3,-1.968912269148861d-1,
     & 1.462378194825279d-2,-9.494011466969378d-3, 8.841980927014995d-2,
     & 1.365939681103561d-1,-4.581458976749384d-1, 2.493087807978574d-2,
     &-3.086157449356948d-1,

     & 2.030240101577890d-1,-1.604051993470744d-1,-4.261881081071458d-2,
     & 3.548990960614399d-2,-2.385139197639330d-1, 2.813538844911155d-2,
     & 1.322698108979628d-1,-4.193004118155286d-1, 4.619192226262432d-1,
     & 3.503630137876658d-1,-1.676937942076145d-1,-4.197859620869001d-1,
     & 2.371167425068487d-1, 9.544339715633922d-2,-7.977760497336660d-3,
     &-2.142349887622066d-1, 2.787357017488912d-3,-2.727958715948025d-1,
     &-4.411860371509994d-1, 5.841274935339456d-2, 1.889358522009181d-1,
     & 3.844955951464681d-1,-3.936906594057928d-2,-1.459885380708758d-1,
     & 3.914773111421913d-1,

     & 4.545454545454545d-2, 9.267829365236101d-1, 2.776251802184447d-2,
     & 3.168675279256530d-1, 6.376779266198016d-1, 1.084840525758060d-3,
     & 7.213222295063185d-2, 2.808713363411516d-1, 6.913661456370040d-1,
     & 3.395456760589434d-1, 1.132473914782909d-1, 2.797560689911409d-1,
     & 6.007841968049583d-1, 4.154741910123092d-2, 5.665116915552598d-3,
     & 1.418994894260662d-1, 2.552880269843342d-1, 5.719450227857957d-1,
     & 7.340148070871727d-1, 9.708387725985236d-1, 7.829335765062837d-1,
     & 1.873789314141045d-1, 2.225789484479931d-3, 2.180183519712125d-2,
     & 2.844612124993355d-1,

     &-4.657983524569527d-2, 2.052474046479262d-1,-1.586675694022309d-1,
     & 4.638997348437335d-1,-4.173198995980383d-1, 1.708986727886833d-2,
     &-2.223372719267944d-1, 1.617708051980192d-1,-3.103235795788324d-3,
     & 3.185909108845424d-1, 2.688888454099722d-1,-1.589728180807672d-1,
     &-4.285069382137474d-1, 1.752477931573317d-1, 7.462827013493516d-2,
     &-2.754403636302152d-1,-4.360140833776326d-1, 4.128030112985895d-1,
     &-2.433003672316545d-2,-1.577935389389991d-1, 3.664039233393605d-1,
     & 6.656729519197953d-2, 2.590196889460395d-2,-3.723161437174811d-3,
     &-2.242510779096131d-1,

     &-2.080501487695439d-1,-3.552369121243690d-2, 2.435738399819808d-1,
     & 5.195786316034624d-2, 1.560922856091977d-1, 4.432264863065738d-1,
     &-4.077027950941368d-1,-2.415004895938218d-1,-2.073350388159000d-3,
     & 3.287406660525073d-1,-3.981636143517415d-1, 2.385455215479664d-1,
     &-1.691225732487321d-1, 4.025820396288261d-1,-1.050934118998638d-1,
     & 4.158504265635335d-1,-4.760610708551633d-3,-1.968912269148861d-1,
     & 1.462378194825279d-2,-9.494011466969378d-3, 8.841980927014995d-2,
     & 1.365939681103561d-1,-4.581458976749384d-1, 2.493087807978574d-2,
     &-3.086157449356948d-1,

     &-4.657983524569527d-2, 2.052474046479262d-1,-1.586675694022309d-1,
     & 4.638997348437335d-1,-4.173198995980383d-1, 1.708986727886833d-2,
     &-2.223372719267944d-1, 1.617708051980192d-1,-3.103235795788324d-3,
     & 3.185909108845424d-1, 2.688888454099722d-1,-1.589728180807672d-1,
     &-4.285069382137474d-1, 1.752477931573317d-1, 7.462827013493516d-2,
     &-2.754403636302152d-1,-4.360140833776326d-1, 4.128030112985895d-1,
     &-2.433003672316545d-2,-1.577935389389991d-1, 3.664039233393605d-1,
     & 6.656729519197953d-2, 2.590196889460395d-2,-3.723161437174811d-3,
     &-2.242510779096131d-1,

     & 4.773298313335455d-2, 4.545454545454545d-2, 9.068124714121001d-1,
     & 6.791575185911117d-1, 2.731094982755339d-1, 2.692225785031835d-1,
     & 6.853228760422713d-1, 9.317359953964525d-2, 1.392904825472635d-5,
     & 2.989293507616999d-1, 6.384359961153521d-1, 9.033711754557502d-2,
     & 3.056308689107065d-1, 7.391984790122621d-1, 9.831003995774719d-1,
     & 5.346558625658360d-1, 7.446815393159947d-1, 2.979417939633051d-1,
     & 8.064560567921605d-4, 2.564668988677687d-2, 1.714728286881671d-1,
     & 2.364836193554358d-2, 3.014265263158045d-1, 6.358148734697323d-4,
     & 1.767852478085772d-1
     
     & /) , (/ nSphQuad,3,3 /) )
      
!======================================================================!
! STRUCTURE DE DONNEES CONTENANT L'INFORMATION DU MATERIAU             !
!======================================================================!
      type  :: AlphaBeta
         private
         double precision, dimension(16)                    :: Param
         double precision, dimension(-N0+1:N0-1)            :: alpha
         double precision                                   :: da
         double precision, dimension(-N0+1:N0-1,-N0+1:N0-1) :: F
         double precision, dimension(-N0+1:N0-1,-N0+1:N0-1) :: dFp
         double precision, dimension(-N0+1:N0-1,-N0+1:N0-1) :: dFm
         double precision                                   :: dble2int
         logical                                      :: init = .false.
      end type AlphaBeta
!======================================================================!
! POINTEUR VERS UN TYPE ALPHA BETA + PARAMETRES DU MATERIAU            !
!======================================================================!
      type :: ABpointer
        type(AlphaBeta), pointer                      :: AB => NULL()
      end type ABpointer
!======================================================================!
! STRUCTURE DE DONNEES CONTENANT L'HISTORIQUE                          !
!======================================================================!
      type :: PreisachHistory
        private
        double precision, dimension(nSphQuad)         :: lastH
        double precision, dimension(nSphQuad)         :: lastMax
        double precision, dimension(nSphQuad)         :: lastMin
        integer(kind=2), dimension(nSphQuad)          :: nExtrema
        integer(kind=1), dimension(:,:), allocatable  :: prevMax
        integer(kind=1), dimension(:,:), allocatable  :: prevMin
        logical                                       :: init = .false.
      end type PreisachHistory
!======================================================================!
! POINTEUR VERS UN TYPE PREISACH HISTORY                               !
!======================================================================!
      type :: PHpointer
        type(PreisachHistory), pointer                :: PH => NULL()
      end type PHpointer
!======================================================================!
! STRUCTURE DE DONNEES GLOBALE DU MODELE DE PREISACH                   !
!======================================================================!
      type :: PreisachData
         type(PHpointer),dimension(:,:), allocatable  :: GlobalPH
         type(ABpointer),dimension(:), allocatable    :: GlobalAB
         logical, dimension(:), allocatable           :: usePreisach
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

      integer :: i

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
     &               x(j)**3.0d0 + 3.0d0*x(j) )**2.0d0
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
      AB%alpha = 0.5d0*PQParam(6)*x
      AB%da = AB%alpha(1)-AB%alpha(0)

! MISE A L'ECHELLE DE B
      AB%F = 2.0d0*AB%F*PQParam(7)/PQParam(1)

! DERIVEE DE F
! Note : La derivee est multipliee par un facteur 2 qui provient de la
!        sommation des termes dans le modele de Preisach
      do i = -N0+1, N0-1
         do j = -N0+1, N0-1
            if( i==N0-1 .and. j==-N0+1 )then
               AB%dFp(i,j) = 0.0d0
               AB%dFm(i,j) = 0.0d0
            elseif( i==-N0+1 .and. j==-N0+1 )then
              AB%dFp(i,j) = AB%F(i+1,j)/AB%da
              AB%dFm(i,j) = 0.0d0
            elseif( i==N0-1 .and. j==N0-1 )then
              AB%dFp(i,j) = 0.0d0
              AB%dFm(i,j) = AB%F(i,j-1)/AB%da
            elseif( i == N0-1 )then
               AB%dFp(i,j) = 0.0d0
               AB%dFm(i,j) = 0.5d0*( AB%F(i,j-1)-AB%F(i,j+1) )/AB%da
            elseif( j == -N0+1 )then
               AB%dFp(i,j) = 0.5d0*( AB%F(i+1,j)-AB%F(i-1,j) )/AB%da
               AB%dFm(i,j) = 0.0d0
            elseif( i==j )then
               AB%dFp(i,j) = 0.5d0*( AB%F(i+1,j)-AB%F(i,j-1) )/AB%da
               AB%dFm(i,j) = 0.5d0*( AB%F(i,j-1)-AB%F(i+1,j) )/AB%da
            elseif( i>j )then
               AB%dFp(i,j) = 0.5d0*( AB%F(i+1,j)-AB%F(i-1,j) )/AB%da
               AB%dFm(i,j) = 0.5d0*( AB%F(i,j-1)-AB%F(i,j+1) )/AB%da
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

      
! INITIALISATION DE LA VALEUR DE CHAMP AU TEMPS PRECEDENT     
      PH%lastH = 0.0d0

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
! CALCUL DE LA PERMEABILITE                                            !
!======================================================================!
      subroutine PreisachMu( AB, PH, H, mu, err )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)                  :: AB
      type(PreisachHistory), intent(inout)            :: PH
      double precision, dimension(3), intent(in)      :: H
      double precision, dimension(3,3), intent(out)   :: mu
      integer, intent(out)                            :: err

! VARIABLES
      type(PreisachHistory)                           :: PHoriginal
      integer                                         :: i
      double precision                                :: Hi
      double precision                                :: indHi
      integer                                         :: var
      double precision                                :: dMidH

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

! INITIALISATION DE LA PERMEABILITE
      mu(1,1:3) = (/ 1.0d0 , 0.0d0 , 0.0d0 /)
      mu(2,1:3) = (/ 0.0d0 , 1.0d0 , 0.0d0 /)
      mu(3,1:3) = (/ 0.0d0 , 0.0d0 , 1.0d0 /)

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nSphQuad

! PROJECTION DU CHAMP DANS L'ORIENTATION CONSIDEREE
         Hi = SphCoord(i,1)*H(1)+SphCoord(i,2)*H(2)+SphCoord(i,3)*H(3)

! ALGORITHME DE PREISACH
         call MXPreisach( AB, PH, i, Hi, indHi, var )

! AJOUT DE LA CONTRIBUTION DE LA DERIVEE
         if( var == 1 )then
            dMidH = interpF( AB, PH%lastMax(i), PH%lastMin(i), AB%dFp )
            mu = mu + 2.0d0*SphTensor(i,1:3,1:3)*dMidH*SphWeight(i)
         elseif( var == -1 )then
            dMidH = interpF( AB, PH%lastMax(i), PH%lastMin(i), AB%dFm )
            mu = mu + 2.0d0*SphTensor(i,1:3,1:3)*dMidH*SphWeight(i)  
         endif

      enddo

! MISE A L'ECHELLE DE LA PERMEABILITE
      mu = AB%Param(1)*mu

! RETOUR A L'HISTORIQUE DU TEMPS PRECEDENT
      PH = PHoriginal

      err = OK()

      return
      end subroutine PreisachMu
!======================================================================!
! CALCUL DE LA VARIATION DE MU POUR LA METHODE DE NEWTON               !
!======================================================================!
      subroutine DPreisachMu( AB, PH, HVI, k, H, dmu, err )
      implicit none 
! ARGUMENTS
      type(AlphaBeta), intent(inout)                  :: AB
      type(PreisachHistory), intent(inout)            :: PH
      type(VectInterp), intent(in)                    :: HVI
      integer, intent(in)                             :: k
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:,:,:), intent(out) :: dmu
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                         :: i
      integer                                         :: nbPhiH
      double precision                                :: invDu
      double precision, dimension(3)                  :: HdUn
      double precision, dimension(3,3)                :: muP
      double precision, dimension(3,3)                :: muM

! INITIALISATION
      invDu = 0.5d0/CST_DU
      
! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiH = getNbVI(HVI)

      do i = 1, nbPhiH
! ON SHIFT A DROITE DE dU 
         call ShiftBkVI( HVI, CST_DU, H(1:3), i, k, HdUn(1:3), err )
         call PreisachMu(AB, PH, HdUn(1:3), muP(1:3,1:3), err )

! ON SHIFT A GAUCHE DE dU 
         call ShiftBkVI( HVI,-CST_DU, H(1:3), i, k, HdUn(1:3), err )
         call PreisachMu(AB, PH, HdUn(1:3), muM(1:3,1:3), err )

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE           
         dmu(i,1:3,1:3) = (muP - muM)*invDu           
      enddo 

      return
      end subroutine DPreisachMu
!======================================================================!
! CALCUL DE LA DENSITE DE FLUX MAGNETIQUE                              !
!======================================================================!
      subroutine PreisachB( AB, PH, H, B, err )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)                  :: AB
      type(PreisachHistory), intent(inout)            :: PH
      double precision, dimension(3), intent(in)      :: H
      double precision, dimension(3), intent(out)     :: B               
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: i
      integer                                         :: j
      double precision                                :: Hi
      double precision                                :: indHi
      integer                                         :: var
      double precision                                :: Mi
      double precision, dimension(3)                  :: M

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

! INITIALISATION DE LA MAGNETISATION
      M = (/ 0.0d0 , 0.0d0 , 0.0d0 /)

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nSphQuad

! PROJECTION DU CHAMP DANS L'ORIENTATION CONSIDEREE
         Hi = SphCoord(i,1)*H(1)+SphCoord(i,2)*H(2)+SphCoord(i,3)*H(3)

! ALGORITHME DE PREISACH
         call MXPreisach( AB, PH, i, Hi, indHi, var )

! CALCUL DE LA CONTRIBUTION A LA MAGNETISATION
         Mi = -AB%F(N0-1,-N0+1)

         if( PH%nExtrema(i) == 2 )then
            Mi = Mi + 2.0d0*AB%F( NINT(indHi), -N0+1 )

         else
            Mi = Mi + 2.0d0*( interpF( AB, Hi, PH%lastMin(i), AB%F  ) 
     &         + interpF( AB, PH%lastMax(i),
     &           AB%alpha(PH%prevMin(i,PH%nExtrema(i)-2)), AB%F )
     &         - interpF( AB, PH%lastMax(i), PH%lastMin(i), AB%F ) )

            do j = 2, PH%nExtrema(i)-2
               Mi = Mi + 2.0d0*( AB%F(PH%prevMax(i,j),PH%prevMin(i,j-1)) 
     &            - AB%F(PH%prevMax(i,j),PH%prevMin(i,j)) )
            enddo
         endif

! AJOUT DE LA CONTRIBUTION AU VECTEUR MAGNETISATION
         M = M + SphCoord(i,1:3)*Mi*SphWeight(i)

      enddo

! CALCUL DE LA DENSITE DE FLUX
      B = AB%Param(1)*(H+M)

! GESTION DE LA MEMOIRE
      call reSize( PH%prevMax, MAXVAL(PH%nExtrema)-2, err )
      call reSize( PH%prevMin, MAXVAL(PH%nExtrema)-2, err )

      return
      end subroutine PreisachB
!======================================================================!
! ALGORITHME PRINCIPAL DU MODELE DE PREISACH                           !
!======================================================================!
      subroutine MXPreisach( AB, PH, i, Hi, indHi, var )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)                :: AB
      type(PreisachHistory), intent(inout)          :: PH
      integer, intent(in)                           :: i
      double precision, intent(inout)               :: Hi
      double precision, intent(out)                 :: indHi              
      integer, intent(out)                          :: var

! VARIABLES
      integer                                       :: j
      
! CALCUL DES EXTREMA
      if( Hi > AB%alpha( N0-1 ) ) Hi = AB%alpha( N0-1 )
      if( Hi < AB%alpha(-N0+1 ) ) Hi = AB%alpha(-N0+1 )
      indHi = getIndex( AB, Hi )

! CHAMP CROISSANT
      if( Hi > PH%lastH(i) )then
         var = 1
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
            else if( indHi < DBLE(PH%prevMax(i,j)) )then
               PH%nExtrema(i) = j+2
               PH%lastMax(i) = Hi
               PH%lastMin(i) = AB%alpha( PH%prevMin(i,j) )
               exit
            endif
         enddo

! CHAMP DECROISSANT
      else if( Hi < PH%lastH(i) )then
         var = -1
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
            else if( indHi > DBLE(PH%prevMin(i,j)) )then
               PH%nExtrema(i) = j+2
               PH%lastMax(i) = AB%alpha( PH%prevMax(i,j) )
               PH%lastMin(i) = Hi
               exit
            endif
         enddo

! CHAMP INCHANGE  
      else
         var = 0
      
      endif

! MISE A JOUR DE LA PRECEDENTE VALEUR DE CHAMP MAGNETIQUE
      PH%lastH(i) = Hi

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
        
         if( currentSize(2) == DEFAULT_SIZE )then
            err = OK()
            return
         endif
        
! RETOUR A LA TAILLE MINIMALE           
         allocate( tempMatrix(currentSize(1),DEFAULT_SIZE), stat=err )
         if(err /=0)then
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'Preisach_reSize')
            return
         endif
         tempMatrix(1:currentSize(1),1:jMax) = 
     &      DynamicMatrix(1:currentSize(1),1:jMax)
         deallocate( DynamicMatrix )
        
         allocate( DynamicMatrix(currentSize(1),DEFAULT_SIZE) )
         DynamicMatrix(1:currentSize(1),1:jMax) =
     &      tempMatrix(1:currentSize(1),1:jMax)
         deallocate( tempMatrix )

! CAS POUR TAILLE AGGRANDIE     
      else
        
         if( jMax < currentSize(2) )then
            err = OK()
            return
         endif
        
! LA MATRICE EST PLEINE, IL FAUT L'AGGRANDIR
         allocate( tempMatrix(currentSize(1),
     &      currentSize(2)+DEFAULT_SIZE), stat=err )
         if(err /=0)then
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'Preisach_reSize')
            return
         endif
         tempMatrix(1:currentSize(1),1:jMax) =
     &      DynamicMatrix(1:currentSize(1),1:jMax)
         deallocate( DynamicMatrix )
        
         allocate( DynamicMatrix(currentSize(1),
     &      currentSize(2)+DEFAULT_SIZE), stat=err )
         if(err /=0)then
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'Preisach_reSize')
            return
         endif
         DynamicMatrix(1:currentSize(1),1:jMax) =
     &      tempMatrix(1:currentSize(1),1:jMax)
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

! CORRECTION D'ARRONDIS
      if( Hb > Ha )then
         indHa(1) = CEILING( getIndex(AB,Ha) )
         indHa(2) = indHa(1)
         indHa(3) = FLOOR( getIndex(AB,Ha) )
         indHa(4) = indHa(3)

         indHb(1) = CEILING( getIndex(AB,Ha) )
         indHb(2) = FLOOR( getIndex(AB,Ha) )
         indHb(3) = indHb(2)
         indHb(4) = indHb(1)

! CAS NORMAL
      else
         indHa(1) = CEILING( getIndex(AB,Ha) )
         indHa(2) = indHa(1)
         indHa(3) = FLOOR( getIndex(AB,Ha) )
         indHa(4) = indHa(3)

         indHb(1) = CEILING( getIndex(AB,Hb) )
         indHb(2) = FLOOR( getIndex(AB,Hb) )
         indHb(3) = indHb(2)
         indHb(4) = indHb(1)
      endif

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