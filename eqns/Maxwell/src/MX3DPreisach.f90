      module MX3DPreisachMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use IOStreamMod
      use ElementMod
      use VectorialInterpolationMod
      use MeshMod
      use QuadratureMod
      use TransformMod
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
      integer, parameter, private                   :: nbSphQuad = 25
! VECTEUR UNITAIRES DE CHACUNE DES ORIENTATIONS      
      double precision, dimension(nbSphQuad,3), parameter, private :: 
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

     &  /) , (/ nbSphQuad,3 /) )
! POIDS DE LA QUADRATURE
      double precision, dimension(nbSphQuad), parameter, private :: 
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
      double precision, dimension(nbSphQuad,3,3), parameter, private ::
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
     
     & /) , (/ nbSphQuad,3,3 /) )
      
!======================================================================!
! STRUCTURE DE DONNEES CONTENANT L'INFORMATION DU MATERIAU             !
!======================================================================!
      type  :: AlphaBeta
         private
         double precision, dimension(16)              :: Param
         double precision, dimension(-N0+1:N0-1)      :: alpha
         double precision                             :: da
         double precision, dimension(-N0+1:N0-1,-N0+1:N0-1) :: F
         double precision, dimension(-N0+1:N0-1,-N0+1:N0-1) :: dFp
         double precision, dimension(-N0+1:N0-1,-N0+1:N0-1) :: dFm
         double precision                             :: dble2int
         logical                                      :: init = .false.
      end type AlphaBeta
!======================================================================!
! POINTEUR VERS UN TYPE ALPHA BETA + PARAMETRES DU MATERIAU            !
!======================================================================!
      type :: ABpointer
         type(AlphaBeta), pointer                     :: AB => NULL()
      end type ABpointer
!======================================================================!
! STRUCTURE DE DONNEES CONTENANT L'HISTORIQUE                          !
!======================================================================!
      type :: PreisachHistory
        private
        double precision, dimension(3)                :: lastH
        double precision, dimension(3)                :: lastdHdt
        double precision, dimension(nbSphQuad)        :: lastMax
        double precision, dimension(nbSphQuad)        :: lastMin
        integer(kind=2), dimension(nbSphQuad)         :: nbExtrema
        integer(kind=1), dimension(:,:), allocatable  :: prevMax
        integer(kind=1), dimension(:,:), allocatable  :: prevMin
        logical                                       :: init = .false.
      end type PreisachHistory
!======================================================================!
! POINTEUR VERS UN TYPE PREISACH HISTORY                               !
!======================================================================!
      type :: PHpointer
         type(PreisachHistory), pointer               :: PH => NULL()
      end type PHpointer
!======================================================================!
! STRUCTURE DE DONNEES GLOBALE DU MODELE DE PREISACH                   !
!======================================================================!
      type :: MXPreisachData
         private
! HISTORIQUE GLOBAL DE PREISACH
         type(PHpointer),dimension(:,:), public,  
     &      allocatable                               :: GlobalPH
! FONCTIONS DU DOMAINE DE PREISACH
         type(ABpointer),dimension(:), public, 
     &      allocatable                               :: GlobalAB
! GESTION DE L'UTILISATION DU MODELE
         logical, dimension(:), public, allocatable   :: usePreisach
! ELEMENT DE REFERENCE
         type(ElementData), pointer                   :: ED     =>NULL()
! MAILLLAGE 
         type(MeshData), pointer                      :: MD     =>NULL()
         integer                                      :: nbMaterial  = 0
         integer                                      :: nbElement   = 0
! QUADRATURE
         type(QuadratureData), pointer                :: QD     =>NULL()
         integer                                      :: nbQuad3D    = 0
         double precision, dimension(:,:), pointer    :: Quad3D =>NULL()
! INTERPOLANT VECTORIEL
         type(VectInterp)                             :: HVI
! LE CHAMP MAGNETIQUE
         double precision,dimension(:), pointer       :: H      =>NULL()
         double precision,dimension(:,:), pointer     :: Hk     =>NULL()
         double precision,dimension(:), pointer       :: dHdt   =>NULL()
         double precision,dimension(:,:), pointer     :: dHkdt  =>NULL()  
! SYSTEME LOCAL
         integer, dimension(:), pointer            :: elNumbr   =>NULL()
         double precision, dimension(:,:), pointer :: elVert    =>NULL()
         integer, dimension(:), pointer            :: elVertInd =>NULL()
         double precision, dimension(:), pointer   :: elEdgeSign=>NULL()
! GESTION D'INITIALISATION 
         logical                                :: INITIALIZED = .false.
      end type MXPreisachData
!======================================================================!
! FONCTIONS PRIVES                                                     !
!======================================================================!
      private                             :: InitAlphaBeta
      private                             :: isAlphaBetaInitialized
      private                             :: InitPreisachHistory
      private                             :: isPreisachHistInitialized
      private                             :: MXPreisach
      private                             :: UpdatePreisachHistory
      private                             :: WritePreisachHistory
      private                             :: ReadPreisachHistory
      private                             :: clamp
      private                             :: proji
      private                             :: reSize
      private                             :: getIndex
      private                             :: interpF
      contains
!======================================================================!
!                                                                      !
!======================================================================!

!======================================================================!
!                                                                      !
!                       SOUS ROUTINES GLOBALES                         !
!                                                                      !
!======================================================================!

!======================================================================!
! INITIALISATION DE LA STRUCTURE GLOBALE DE PREISACH                   !
!======================================================================!
      subroutine MXPreisachInitialize(PRD, MD, ED, QD, err)
      implicit none

! ARGUMENTS
      type(MXPreisachData), intent(inout)             :: PRD
      type(MeshData), pointer, intent(inout)          :: MD
      type(ElementData), pointer, intent(inout)       :: ED
      type(QuadratureData), pointer, intent(inout)    :: QD
      integer, intent(inout)                          :: err

! VARIABLE(S)
      character(len=16)                               :: HPsiType

! GESTION DES ERREUR(S)
      character(len=CST_BUFFLEN)                      :: from

! INITIALISATION
      from = 'MXPreisachInitialize'

! CONNECTION AU MAILLAGE
      if(associated(MD))then 
         if(isMeshInitialized(MD))then 
            PRD%MD => MD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Maillage non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Maillage => NULL()')
      endif
      PRD%nbMaterial = getMeshNbElTag(MD, err)
      PRD%nbElement  = getMeshNbElement(MD, err)

! CONNECTION A L'ELEMENT DE REFERENCE
      if(associated(ED))then 
         if(isElementInitialized(ED))then 
            PRD%ED => ED
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Element non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Element => NULL()')
      endif
      
! CONNECTION AUX DONNEES D'INTEGRATION NUMERIQUE
      if(associated(QD))then
         if(isQuadratureInitialized(QD))then 
            PRD%QD => QD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Quadrature non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Quadrature => NULL()')
      endif
      PRD%nbQuad3D = getQuadNbPoint(PRD%QD, 3, err)
      call getQuadPoint(PRD%QD, 3, PRD%Quad3D,err)

! ALLOCATION DES POINTEURS
      allocate(PRD%H(MAXNBELDOF),stat=err)
      if(err==0) allocate(PRD%Hk(3,MAXQUAD),stat=err)
      if(err==0) allocate(PRD%dHdt(MAXNBELDOF),stat=err)
      if(err==0) allocate(PRD%dHkdt(3,MAXQUAD), stat=err)
      if(err==0) allocate(PRD%elVertInd(MAXNBELDOF), stat=err)
      if(err==0) allocate(PRD%elVert(3,MAXNBELDOF), stat=err)
      if(err==0) allocate(PRD%elNumbr(MAXNBELDOF), stat=err)
      if(err==0) allocate(PRD%elEdgeSign(MAXNBELDOF),stat=err)
      if(err/=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, from, 'memoire insuffisante')
         return
      endif
      
! INITIALISATION DES INTERPOLANTS
      if(getVarDOF(PRD%ED,'H',err) > 0)then 
         HPsiType = getVarInterpType(PRD%ED,'H',err)      
         call newVI(PRD%HVI, PRD%Quad3D, PRD%nbQuad3D, HPsiType, err)
      endif

! ALLOCATION DES MATRICES DE POINTEURS
      allocate(PRD%GlobalAB(PRD%nbMaterial), stat=err)
      if(err==0) allocate(PRD%usePreisach(PRD%nbMaterial), stat=err)
      if(err/=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, from, 'memoire insuffisante')
         return
      endif

! STATUT DE L'INITIALISATION
      PRD%usePreisach = .false.
      PRD%INITIALIZED = .true.

      return
      end subroutine MXPreisachInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isMXPreisachInitialized( PRD )
      implicit none
! ARGUMENTS
      type(MXPreisachData), intent(inout)             :: PRD

      isMXPreisachInitialized = PRD%INITIALIZED
      return
      end function isMXPreisachInitialized
!======================================================================!
! INITIALISATION DES PROPRIETES DES MATERIAUX                          !
!======================================================================!
      subroutine MXInitializeGlobalAB(PRD, material, PQType, PQParam,
     &                                err)
      implicit none

! ARGUMENTS
      type(MXPreisachData), intent(inout)             :: PRD
      integer, intent(in)                             :: material
      character(len=*), intent(in)                    :: PQType
      double precision, dimension(:), intent(in)      :: PQParam
      integer, intent(inout)                          :: err

      if( trim(PQtype)=='PREISACH' )then
         PRD%usePreisach(material) = .true.
         allocate( PRD%GlobalAB(material)%AB, stat=err )
         if(err /= 0)then
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'MXInitializeGlobalAB', 
     &                           'memoire insuffisante')
            return
         endif

         call InitAlphaBeta(PRD%GlobalAB(material)%AB, PQParam, err)
         
      endif

      return
      end subroutine MXInitializeGlobalAB
!======================================================================!
! INITIALISATION DE L'HISTORIQUE                                       !
!======================================================================!
      subroutine MXInitializeGlobalPH( PRD, err )
      implicit none

! ARGUMENTS
      type(MXPreisachData), intent(inout)             :: PRD
      integer, intent(inout)                          :: err

! VARIABLES
      integer                                         :: e
      integer                                         :: k
      integer                                         :: material

! GESTION DES ERREURS 
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''

! INITIALISATION
      from = 'MXInitializeGlobalPH'

! ALLOCATION DE LA MATRICE DE POINTEURS
      allocate(PRD%GlobalPH(PRD%nbElement,PRD%nbQuad3D), stat=err)
      if(err/=0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

      do e = 1, PRD%nbElement
         material = getMeshElTag(PRD%MD,e,err)
         
         if( PRD%usePreisach(material) )then

            do k = 1, PRD%nbQuad3D
               allocate( PRD%GlobalPH(e,k)%PH, stat=err )
               if(err/=0)then
                  err = MEMORY_ERR()
                  message = 'memoire insuffisante'
                  call WriteErrMessage(err, from, message)
                  return
               endif
               
               call InitPreisachHistory( PRD%GlobalAB(material)%AB,
     &                 PRD%GlobalPH(e,k)%PH, err)
            enddo

         endif

      enddo

      return
      end subroutine MXInitializeGlobalPH
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPreisachFinalize( PRD, err)
      implicit none
! ARGUMENT
      type(MXPreisachData), intent(inout)             :: PRD
      integer, intent(inout)                          :: err

! VARIABLES
      integer                                         :: e
      integer                                         :: k
      integer                                         :: nbMaterial
      integer                                         :: nbElement
      integer                                         :: nbQuad

! VERIFICATION
      if(.not. PRD%INITIALIZED)then
         err = OK()
         return
      endif

      call delVI(PRD%HVI, err)
      nullify(PRD%ED)
      nullify(PRD%MD)
      nullify(PRD%QD)
      nullify(PRD%Quad3D)

      deallocate(PRD%H)
      deallocate(PRD%Hk)
      deallocate(PRD%dHdt)
      deallocate(PRD%dHkdt)
      deallocate(PRD%elVertInd)
      deallocate(PRD%elVert)
      deallocate(PRD%elNumbr)
      deallocate(PRD%elEdgeSign)

      nullify(PRD%H)
      nullify(PRD%Hk)
      nullify(PRD%dHdt)
      nullify(PRD%dHkdt)
      nullify(PRD%elVertInd)
      nullify(PRD%elVert)
      nullify(PRD%elNumbr)
      nullify(PRD%elEdgeSign)

! FINALISATION DE PREISACH HISTORY
      if( usePreisach(PRD) )then
         do e = 1, PRD%nbElement
            do k = 1, PRD%nbQuad3D
               if( associated(PRD%GlobalPH(e,k)%PH) )then
                  deallocate(PRD%GlobalPH(e,k)%PH%prevMin)
                  deallocate(PRD%GlobalPH(e,k)%PH%prevMax)
                  deallocate(PRD%GlobalPH(e,k)%PH)
                  nullify(PRD%GlobalPH(e,k)%PH)
               endif
            enddo
         enddo
         deallocate(PRD%GlobalPH)
      endif

    ! FINALISATION DE ALPHA BETA
      do k = 1, PRD%nbMaterial
         if( associated(PRD%GlobalAB(k)%AB) )then
            deallocate(PRD%GlobalAB(k)%AB)
            nullify(PRD%GlobalAB(k)%AB)
            PRD%usePreisach(k) = .false.
         endif
      enddo
      deallocate(PRD%GlobalAB)
      deallocate(PRD%usePreisach)

      PRD%INITIALIZED = .false.

      err = OK()

      return
      end subroutine MXPreisachFinalize
!======================================================================!
! MISE A JOUR DE LA STRUCTURE CONTENANT L'HISTORIQUE DE PREISACH       !
!======================================================================!
      subroutine MXUpdateGlobalPH( PRD, SOL, dSOLdt, err )
      implicit none
! ARGUMENTS
      type(MXPreisachdata), intent(inout)             :: PRD
      double precision, dimension(:), intent(in)      :: SOL
      double precision, dimension(:), intent(in)      :: dSOLdt
      integer, intent(out)                            :: err

! VARIABLE(S) 
      integer                                         :: e 
      integer                                         :: k
      integer                                         :: material
      integer                                         :: elNbEdge
      double precision                                :: jac
      double precision, dimension(3,3)                :: Bk

! MISE A JOUR DE L'HISTORIQUE
      write(IOS_STDOUT,'(a)') "Mise a jour de l'historique de Preisach"

! RECUPERATION DE DONNEES         
      elNbEdge = getElNbEdge(PRD%ED,err)

! BOUCLE SUR LES ELEMENTS
      do e = 1, PRD%nbElement

! RECUPERATION DU MATERIAUX
         material = getMeshElTag(PRD%MD, e, err)
         if( PRD%usePreisach(material) )then

! ON VA CHERCHER LA NUMEROTATION LOCALE
            call getMeshElNumbr(PRD%MD, e, PRD%elNumbr, err)
            call getMeshElVertex(PRD%MD, e, PRD%elVert, err)
            call getMeshElPeriodicVertInd(PRD%MD, e, PRD%elVertInd, err)

! LA MATRICE DE TRANSFORMATION DES DERIVEES
            call BkMat(PRD%elVert, Bk, jac, err)
         
            if(getVarDOF(PRD%ED, 'H', err) > 0)then      
! L'ORIENTATION DES ARRETES
               PRD%elEdgeSign(1:elNbEdge) = 
     &            EdgeVectSign(PRD%ED, PRD%elVertInd)
     
! LES COEFFICIENTS 
               call getElVarCoef(PRD%ED, 'H', PRD%elNumbr, SOL,
     &                  PRD%H, err)

! TRANSFORMATION DES INTERPOLANTS
               call evalBkVI(PRD%HVI, Bk, PRD%elEdgeSign, err)

! INTERPOLATION DE H EN TOUT POINT DE Quad
               call InterpBkVI(PRD%HVI, PRD%H, PRD%Hk, err)

               call getElVarCoef
     &         (
     &         PRD%ED,'H',PRD%elNumbr, dSOLdt, PRD%dHdt, err
     &         )
! INTERPOLATION DE LA DERIVEE 
               call InterpBkVI(PRD%HVI, PRD%dHdt, PRD%dHkdt, err)

            endif

! MISE A JOUR DE L'HISTORIQUE LOCAL
            do k = 1, PRD%nbQuad3D
               call UpdatePreisachHistory( PRD%GlobalAB(material)%AB,
     &                  PRD%GlobalPH(e,k)%PH, PRD%Hk(1:3,k), 
     &                  PRD%dHkdt(1:3,k), err )
            enddo

         endif

      enddo      

      return
      end subroutine MXUpdateGlobalPH
!======================================================================!
! ECRITURE DE L'HISTORIQUE DE PREISACH                                 !
!======================================================================!
      subroutine MXWriteGlobalPH( PRD, iterNb, err )
      implicit none
! ARGUMENTS
      type(MXPreisachdata), intent(inout)             :: PRD
      integer, intent(in)                             :: iterNb
      integer, intent(out)                            :: err

! VARIABLE(S) 
      integer                                         :: material
      integer                                         :: e
      integer                                         :: k

! VERIFICATION D'UNE SOLUTION VALIDE
      if( iterNb<0 )then
         err = OK()
         return
      endif

! VERIFICATION DE L'UTILISATION DU MODELE DE PREISACH
      if(.not. usePreisach(PRD) )then
         err = OK()
         return
      endif

! ECRITURE DE L'HISTORIQUE
      write(IOS_STDOUT,'(a)') "Ecriture de l'historique de Preisach"

! ON REMPLACE LE FICHIER D'HISTORIQUE PRECEDENT
      open(unit=IOS_GPH, file='Daryl.gph', status='replace')
      write(IOS_GPH, '(i0)') iterNb
      write(IOS_GPH, '(i0)') PRD%nbElement
      write(IOS_GPH, '(i0)') PRD%nbQuad3D

      do e = 1, PRD%nbElement
         material = getMeshElTag(PRD%MD, e, err)
         
         if( PRD%usePreisach(material) )then
            write(IOS_GPH,*)
            do k = 1, PRD%nbQuad3D
               call WritePreisachHistory( PRD%GlobalPH(e,k)%PH, err)
            enddo
         endif
      enddo

! FERMETURE DU FICHIER
      close(IOS_GPH)

      return
      end subroutine MXWriteGlobalPH
!======================================================================!
! LECTURE DE L'HISTORIQUE DE PREISACH                                 !
!======================================================================!
      subroutine MXReadGlobalPH( PRD, iterNb, err )
      implicit none
! ARGUMENTS
      type(MXPreisachdata), intent(inout)             :: PRD
      integer, intent(in)                             :: iterNb
      integer, intent(out)                            :: err

! VARIABLE(S) 
      integer                                         :: material
      integer                                         :: e
      integer                                         :: k
      integer                                         :: iterNb_check
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message = ''   

! ECRITURE DE L'HISTORIQUE
      write(IOS_STDOUT,'(a)') "Lecture de l'historique de Preisach"

! INITIALISATION
      from = 'MXReadGlobalPH'

! ON REMPLACE LE FICHIER D'HISTORIQUE PRECEDENT
      open(unit=IOS_GPH, file='Daryl.gph', status='old', action='read')
      read(IOS_GPH,*) iterNb_check
      if( iterNb /= iterNb_check )then
         err = FAILURE()
         message = 'Le fichier d''historique Daryl.gph ne correspond'//
     &             ' pas a la solution de depart'
         call WriteErrMessage(err,from, message)
         return
      endif   

      read(IOS_GPH,*)
      read(IOS_GPH,*)

      do e = 1, PRD%nbElement
         material = getMeshElTag(PRD%MD, e, err)
         
         if( PRD%usePreisach(material) )then
            read(IOS_GPH,*)
            do k = 1, PRD%nbQuad3D
               call ReadPreisachHistory( PRD%GlobalPH(e,k)%PH, err)
            enddo
         endif
      enddo

! FERMETURE DU FICHIER
      close(IOS_GPH)

      return
      end subroutine MXReadGlobalPH
!======================================================================!
! VERIFICATION DE L'UTILISATION DE PREISACH                            !
!======================================================================!
      logical function usePreisach( PRD )
      implicit none
! ARGUMENT(S)
      type(MXPreisachData), intent(in)                  :: PRD

      usePreisach = any(PRD%usePreisach)

      return
      end function usePreisach
!======================================================================!
!                                                                      !
!======================================================================!

!======================================================================!
!                                                                      !
!                        SOUS ROUTINES LOCALES                         !
!                                                                      !
!======================================================================!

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
      subroutine InitPreisachHistory(AB, PH, err)
      implicit none

! ARGUMENTS
      type(AlphaBeta),intent(inout)                   :: AB
      type(PreisachHistory), intent(inout)            :: PH
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: i
      integer                                         :: j
      integer                                         :: pas
      integer                                         :: offset
      double precision                                :: proj
      double precision, dimension(3)                  :: M 
      double precision, dimension(3,3)                :: mu
      double precision, dimension(3)                  :: InitialState    

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      
! VERIFICATION DE L'INITIALISATION
      if( .not. isAlphaBetaInitialized(AB) )then
        message = 'AB non initialise'
         err = FAILURE()
         call WriteErrMessage(err, 'InitPreisachHistory', message)
         return
      endif

! RECUPERATION DE LA DIRECTION DE SATURATION INITIALE
      InitialState = AB%Param(3:5)  

! INITIALISATION DE LA VALEUR DE CHAMP AU TEMPS PRECEDENT
      PH%lastH = 0.0d0

! ALLOCATION DE LA MEMOIRE
      allocate(PH%prevMax(nbSphQuad,17), stat=err)
      if(err==0) allocate(PH%prevMin(nbSphQuad,17), stat=err)
      if(err /=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'InitPreisachHistory')
         return
      endif
      
      PH%prevMax(1:nbSphQuad,1) =  N0-1
      PH%prevMin(1:nbSphQuad,1) = -N0+1

! CHANGEMENT AU STATUT DE L'INITIALISATION
      PH%init = .true.

! CAS DEMAGNETISE
      PH%nbExtrema(1:nbSphQuad) = 17
      pas = 8
      offset = 2
      do i = 1 , nbSphQuad
          do j = 2 , 16
              PH%prevMax(i,j) = (17-j)*pas + offset
              PH%prevMin(i,j) = (j-1)*pas - N0 + offset
          enddo
      enddo
      PH%lastMax(1:nbSphQuad) = 0.0d0
      PH%lastMin(1:nbSphQuad) = 0.0d0

! CAS SATURE DANS LA DIRECTION DONNEE PAR InitialState      
      if( .not. all(InitialState == (/ 0.0d0, 0.0d0, 0.0d0 /)) )then
        do i = 1 , nbSphQuad
            proj = InitialState(1)*SphCoord(i,1) + 
     &             InitialState(2)*SphCoord(i,2) +
     &             InitialState(3)*SphCoord(i,3)
            if ( proj > 0 ) then
                PH%nbExtrema(i) = 3
                PH%lastMax(i) = AB%alpha(N0-1)
                PH%lastMin(i) = 0.0d0
            else if ( proj < 0 ) then
                PH%nbExtrema(i) = 3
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
! ALGORITHME PRINCIPAL DU MODELE DE PREISACH                           !
!======================================================================!
      subroutine MXPreisach( AB, PH, H, i, Hi, indHi, var, rev )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)                :: AB
      type(PreisachHistory), intent(inout)          :: PH
      double precision, dimension(3), intent(in)    :: H
      integer, intent(in)                           :: i
      double precision, intent(out)                 :: Hi
      double precision, intent(out)                 :: indHi 
      integer, intent(out)                          :: var
      logical, intent(out)                          :: rev

! VARIABLES
      integer                                       :: j
      double precision                              :: lastHi 

! INITIALISATION DU RENVERSEMENT
      rev = .false.

! PROJECTION DU CHAMP DANS L'ORIENTATION CONSIDEREE
      Hi     = proji(H,i)
      Hi     = clamp( Hi, AB%alpha(-N0+1), AB%alpha(N0-1) )
      indHi  = getIndex( AB, Hi )

! PROJECTION DU CHAMP PRECEDENT
      lastHi = proji(PH%lastH,i)
      lastHi = clamp( lastHi, AB%alpha(-N0+1), AB%alpha(N0-1) )    

! CALCUL DES EXTREMA  
! CHAMP CROISSANT
      if( Hi > lastHi )then
         var = 1
         do j = PH%nbExtrema(i)-1, 0, -1
! SATURATION
            if( j == 0 )then
                PH%nbExtrema(i) = 2
                PH%lastMax(i) = AB%alpha( N0-1 )
                PH%lastMin(i) = AB%alpha(-N0+1 )
! CHANGEMENT DE DERIVEE, CREATION D'UN NOUVEL EXTREMUM
            else if( j==PH%nbExtrema(i)-1 )then
               if( Hi<PH%lastMax(i) )then
                  rev = .true.
                  PH%nbExtrema(i) = j+2
                  PH%prevMax(i,j) = NINT( getIndex(AB,PH%lastMax(i)) )
                  PH%prevMin(i,j) = NINT( getIndex(AB,PH%lastMin(i)) )
                  PH%lastMax(i) = Hi
                  exit
               endif
! WIPE-OUT
            else if( indHi < DBLE(PH%prevMax(i,j)) )then
               PH%nbExtrema(i) = j+2
               PH%lastMax(i) = Hi
               PH%lastMin(i) = AB%alpha( PH%prevMin(i,j) )
               exit
            endif
         enddo

! CHAMP DECROISSANT
      else if( Hi < lastHi )then
         var = -1
         do j =  PH%nbExtrema(i)-1, 0, -1
! SATURATION
            if( j == 0 )then
                PH%nbExtrema(i) = 2
                PH%lastMax(i) = AB%alpha( N0-1 )
                PH%lastMin(i) = AB%alpha(-N0+1 )
! CHANGEMENT DE DERIVEE, CREATION D'UN NOUVEL EXTREMUM
            else if( j==PH%nbExtrema(i)-1 )then
               if( Hi>PH%lastMin(i) )then
                  rev = .true.
                  PH%nbExtrema(i) = j+2
                  PH%prevMax(i,j) = NINT( getIndex(AB,PH%lastMax(i)) )
                  PH%prevMin(i,j) = NINT( getIndex(AB,PH%lastMin(i)) )
                  PH%lastMin(i) = Hi
                  exit
               endif
! WIPE-OUT
            else if( indHi > DBLE(PH%prevMin(i,j)) )then
               PH%nbExtrema(i) = j+2
               PH%lastMax(i) = AB%alpha( PH%prevMax(i,j) )
               PH%lastMin(i) = Hi
               exit
            endif
         enddo

! CHAMP INCHANGE  
      else
         var = 0
      
      endif

      return
      end subroutine MXPreisach
!======================================================================!
! CALCUL DE LA PERMEABILITE                                            !
!======================================================================!
      subroutine PreisachMu( AB, PH, H, dHdt, mu, err )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)                  :: AB
      type(PreisachHistory), intent(inout)            :: PH
      double precision, dimension(3), intent(in)      :: H
      double precision, dimension(3), intent(in)      :: dHdt
      double precision, dimension(3,3), intent(out)   :: mu
      integer, intent(out)                            :: err

! VARIABLES
      type(PreisachHistory)                           :: PHoriginal
      integer                                         :: i
      double precision                                :: Hi
      double precision                                :: indHi
      integer                                         :: var
      logical                                         :: rev
      double precision                                :: dMidH
      double precision                                :: dHidt1, dHidt2
      double precision                                :: Cm, Cp

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      
! VERIFICATION DE L'INITIALISATION
      if( .not. isAlphaBetaInitialized(AB) )then
        message = 'AB non initialise'
         err = FAILURE()
         call WriteErrMessage(err, 'PreisachMu', message)
         return
      endif

      if( .not. isPreisachHistInitialized(PH) )then
        message = 'PH non initialise'
         err = FAILURE()
         call WriteErrMessage(err, 'PreisachMu', message)
        return
      endif

! COPIE TEMPORAIRE DE L'HISTORIQUE
      PHoriginal = PH

! INITIALISATION DE LA PERMEABILITE
      mu(1,1:3) = (/ 1.0d0 , 0.0d0 , 0.0d0 /)
      mu(2,1:3) = (/ 0.0d0 , 1.0d0 , 0.0d0 /)
      mu(3,1:3) = (/ 0.0d0 , 0.0d0 , 1.0d0 /)

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nbSphQuad

! ALGORITHME DE PREISACH
         call MXPreisach( AB, PH, H, i, Hi, indHi, var, rev )
  
! CAS DE CHANGEMENT DE DERIVEE PREMIERE
         if( rev )then
            dHidt1 = proji(PHoriginal%lastdHdt,i)
            dHidt2 = proji(dHdt,i)
            if( dHidt2 > dHidt1  )then
               Cm = clamp(dHidt1/(dHidt1-dHidt2), 0.0d0, 1.0d0)
               Cp = 1.0d0 - Cm
            elseif( dHidt2 < dHidt1 )then
               Cp = clamp(dHidt1/(dHidt1-dHidt2), 0.0d0, 1.0d0)
               Cm = 1.0d0 - Cp
            else
               if(var>0)then
               Cp = 1.0d0
               Cm = 0.0d0
               elseif(var<0)then
               Cp = 0.0d0
               Cm = 1.0d0
               else
               Cp = 0.5d0
               Cm = 0.5d0
               endif
            endif
            dMidH = 
     &       Cp*interpF(AB, PH%lastMax(i), PH%lastMin(i), AB%dFp)+
     &       Cm*interpF(AB, PH%lastMax(i), PH%lastMin(i), AB%dFm)
         
! ! CAS NORMAL
         else
            if(var>0)then
               dMidH = interpF(AB, PH%lastMax(i), PH%lastMin(i), AB%dFp)
            elseif(var<0)then
               dMidH = interpF(AB, PH%lastMax(i), PH%lastMin(i), AB%dFm)
            else
               dMidH = 
     &          0.5d0*interpF(AB, PH%lastMax(i), PH%lastMin(i), AB%dFp)+
     &          0.5d0*interpF(AB, PH%lastMax(i), PH%lastMin(i), AB%dFm)
            endif
         endif

! AJOUT DE LA CONTRIBUTION DE LA DERIVEE
         mu = mu + 2.0d0*SphTensor(i,1:3,1:3)*dMidH*SphWeight(i)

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
      subroutine DPreisachMu( AB, PH, HVI, k, H, dHdt, dmu, err )
      implicit none 
! ARGUMENTS
      type(AlphaBeta), intent(inout)                  :: AB
      type(PreisachHistory), intent(inout)            :: PH
      type(VectInterp), intent(in)                    :: HVI
      integer, intent(in)                             :: k
      double precision, dimension(:), intent(in)      :: H
      double precision, dimension(:), intent(in)      :: dHdt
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
         call PreisachMu( AB, PH, HdUn(1:3), dHdt(1:3), muP(1:3,1:3),
     &                    err )

! ON SHIFT A GAUCHE DE dU 
         call ShiftBkVI( HVI,-CST_DU, H(1:3), i, k, HdUn(1:3), err )
         call PreisachMu( AB, PH, HdUn(1:3), dHdt(1:3), muM(1:3,1:3),
     &                    err )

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
      type(PreisachHistory)                           :: PHoriginal
      integer                                         :: i
      integer                                         :: j
      double precision                                :: Hi
      double precision                                :: indHi
      integer                                         :: var
      logical                                         :: rev
      double precision                                :: Mi
      double precision, dimension(3)                  :: M

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      
! VERIFICATION DE L'INITIALISATION
      if( .not. isAlphaBetaInitialized(AB) )then
        message = 'AB non initialise'
         err = FAILURE()
         call WriteErrMessage(err, 'PreisachB', message)
         return
      endif

      if( .not. isPreisachHistInitialized(PH) )then
        message = 'PH non initialise'
         err = FAILURE()
         call WriteErrMessage(err, 'PreisachB', message)
        return
      endif

! COPIE TEMPORAIRE DE L'HISTORIQUE
      PHoriginal = PH

! INITIALISATION DE LA MAGNETISATION
      M = (/ 0.0d0 , 0.0d0 , 0.0d0 /)

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nbSphQuad

! ALGORITHME DE PREISACH
         call MXPreisach( AB, PH, H, i, Hi, indHi, var, rev )

! CALCUL DE LA CONTRIBUTION A LA MAGNETISATION
         Mi = -AB%F(N0-1,-N0+1)

         if( PH%nbExtrema(i) == 2 )then
            Mi = Mi + 2.0d0*AB%F( NINT(indHi), -N0+1 )

         else
            Mi = Mi + 2.0d0*( interpF(AB, Hi, PH%lastMin(i), AB%F) 
     &         + interpF(AB, PH%lastMax(i),
     &           AB%alpha(PH%prevMin(i,PH%nbExtrema(i)-2)), AB%F)
     &         - interpF(AB, PH%lastMax(i), PH%lastMin(i), AB%F) )

            do j = 2, PH%nbExtrema(i)-2
               Mi = Mi + 2.0d0*( AB%F(PH%prevMax(i,j),PH%prevMin(i,j-1)) 
     &            - AB%F(PH%prevMax(i,j),PH%prevMin(i,j)) )
            enddo
         endif

! AJOUT DE LA CONTRIBUTION AU VECTEUR MAGNETISATION
         M = M + SphCoord(i,1:3)*Mi*SphWeight(i)

      enddo

! CALCUL DE LA DENSITE DE FLUX
      B = AB%Param(1)*(H+M)

! RETOUR A L'HISTORIQUE DU TEMPS PRECEDENT
      PH = PHoriginal

      err = OK()

      return
      end subroutine PreisachB
!======================================================================!
! MISE A JOUR DE LA STRUCTURE CONTENANT L'HISTORIQUE                   !
!======================================================================!
      subroutine UpdatePreisachHistory( AB, PH, H, dHdt, err )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)                  :: AB
      type(PreisachHistory), intent(inout)            :: PH
      double precision, dimension(3), intent(in)      :: H
      double precision, dimension(3), intent(in)      :: dHdt           
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: i
      double precision                                :: Hi
      double precision                                :: indHi
      integer                                         :: var
      logical                                         :: rev

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      
! VERIFICATION DE L'INITIALISATION
      if( .not. isAlphaBetaInitialized(AB) )then
        message = 'AB non initialise'
         err = FAILURE()
         call WriteErrMessage(err, 'UpdatePreisachHistory', message)
         return
      endif

      if( .not. isPreisachHistInitialized(PH) )then
         message = 'PH non initialise'
         err = FAILURE()
         call WriteErrMessage(err, 'UpdatePreisachHistory', message)
        return
      endif

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nbSphQuad

! ALGORITHME DE PREISACH
         call MXPreisach( AB, PH, H, i, Hi, indHi, var, rev )

      enddo

! MISE A JOUR DE LA PRECEDENTE VALEUR DE CHAMP MAGNETIQUE
      PH%lastH    = H
      PH%lastdHdt = dHdt

! GESTION DE LA MEMOIRE
      call reSize( PH%prevMax, MAXVAL(PH%nbExtrema)-2, err )
      call reSize( PH%prevMin, MAXVAL(PH%nbExtrema)-2, err )

      return
      end subroutine UpdatePreisachHistory
!======================================================================!
! ÉCRITURE DE L'HISTORIQUE GLOBAL DE PREISACH                          !
!======================================================================!
      subroutine WritePreisachHistory( PH, err )
      implicit none

! ARGUMENTS
      type(PreisachHistory), intent(inout)          :: PH
      integer, intent(out)                          :: err

! VARIABLES
      integer                                       :: i
      integer                                       :: j
      character(len=16)                             :: int_format

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      
! VERIFICATION DE L'INITIALISATION
      if( .not. isPreisachHistInitialized(PH) )then
         message = 'PH non initialise'
         err = FAILURE()
         call WriteErrMessage(err, 'WritePreisachHistory', message)
         return
      endif
               
! ECRITURE
      write(IOS_GPH, '(i0)') size(PH%prevMax,2)
      write(IOS_GPH,'(E23.16)') PH%lastH(1)
      write(IOS_GPH,'(E23.16)') PH%lastH(2)
      write(IOS_GPH,'(E23.16)') PH%lastH(3)
      write(IOS_GPH,'(E23.16)') PH%lastdHdt(1)
      write(IOS_GPH,'(E23.16)') PH%lastdHdt(2)
      write(IOS_GPH,'(E23.16)') PH%lastdHdt(3)
      
      do i = 1, nbSphQuad
         
         write(IOS_GPH, '(i0)') PH%nbExtrema(i)
         write(IOS_GPH,'(E23.16)') PH%lastMax(i)
         write(IOS_GPH,'(E23.16)') PH%lastMin(i)

         if( PH%nbExtrema(i)>2)then
            write(int_format,'(a1,i0,a3)') '(',PH%nbExtrema(i)-2,'i5)'
            write(IOS_GPH,trim(int_format)) 
     &         (PH%prevMax(i,j), j=1,PH%nbExtrema(i)-2)
            write(IOS_GPH,trim(int_format))
     &         (PH%prevMin(i,j), j=1,PH%nbExtrema(i)-2)
         endif

      enddo
      
      err = OK()

      return
      end subroutine WritePreisachHistory
!======================================================================!
! LECTURE DE L'HISTORIQUE GLOBAL DE PREISACH                           !
!======================================================================!
      subroutine ReadPreisachHistory( PH, err )
      implicit none

! ARGUMENTS
      type(PreisachHistory), intent(inout)          :: PH
      integer, intent(out)                          :: err

! VARIABLES
      integer                                       :: i
      integer                                       :: j
      integer                                       :: sizePrev
      character(len=16)                             :: int_format

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
                     
! DEBUT DE LA LECTURE
      read(IOS_GPH,*) sizePrev

! ALLOCATION DE prevMin et prevMax
      deallocate(PH%prevMax)
      deallocate(PH%prevMin)
      allocate( PH%PrevMax(nbSphQuad,sizePrev), stat=err )
      if(err==0) allocate(PH%prevMin(nbSphQuad,sizePrev), stat=err )
      if(err/=0)then
         message = 'memoire insuffisante'
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'ReadPreisachHistory', message)
         return
      endif

      read(IOS_GPH,*) PH%lastH(1)
      read(IOS_GPH,*) PH%lastH(2)
      read(IOS_GPH,*) PH%lastH(3)
      read(IOS_GPH,*) PH%lastdHdt(1)
      read(IOS_GPH,*) PH%lastdHdt(2)
      read(IOS_GPH,*) PH%lastdHdt(3)
      
      do i = 1, nbSphQuad
         
         read(IOS_GPH,*) PH%nbExtrema(i)
         read(IOS_GPH,*) PH%lastMax(i)
         read(IOS_GPH,*) PH%lastMin(i)

         if( PH%nbExtrema(i)>2)then
            write(int_format,'(a1,i0,a3)') '(',PH%nbExtrema(i)-2,'i5)'
            read(IOS_GPH,trim(int_format))
     &         PH%prevMax(i,1:(PH%nbExtrema(i)-2)) 
            read(IOS_GPH,trim(int_format))
     &         PH%prevMin(i,1:(PH%nbExtrema(i)-2))
         endif
   
      enddo
      
      err = OK()

      return
      end subroutine ReadPreisachHistory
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
            message = 'memoire insuffisante'
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'Preisach.reSize', message)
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
            message = 'memoire insuffisante'
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'Preisach.reSize', message)
            return
         endif
         tempMatrix(1:currentSize(1),1:jMax) =
     &      DynamicMatrix(1:currentSize(1),1:jMax)
         deallocate( DynamicMatrix )
        
         allocate( DynamicMatrix(currentSize(1),
     &      currentSize(2)+DEFAULT_SIZE), stat=err )
         if(err /=0)then
            message = 'memoire insuffisante'
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'Preisach.reSize', message)
            return
         endif
         DynamicMatrix(1:currentSize(1),1:jMax) =
     &      tempMatrix(1:currentSize(1),1:jMax)
         deallocate( tempMatrix )
      
      endif

      return
      end subroutine reSize
!======================================================================!
! PROJECTION SUR L'ORIENTATION i                                       !
!======================================================================!
      function proji( H, i )
      implicit none
      double precision                              :: proji
! ARGUMENTS
      double precision, dimension(3)                :: H
      integer                                       :: i  
      
      proji = SphCoord(i,1)*H(1)+SphCoord(i,2)*H(2)+SphCoord(i,3)*H(3)

      return
      end function proji
!======================================================================!
! CLAMP x ENTRE x0 ET x1                                               !
!======================================================================!
      function clamp( x, x0, x1 )
      implicit none
      double precision                              :: clamp
! ARGUMENTS
      double precision                              :: x, x0, x1
      
      if( x < x0 )then
         clamp = x0
      elseif( x > x1 )then
         clamp = x1
      else
         clamp = x
      endif

      return
      end function clamp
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