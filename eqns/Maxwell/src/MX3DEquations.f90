!======================================================================!
! GESTION DES EQUATIONS DE MAXWELL AVEC FORMULATION EN H
! Roland Rivard, Maxime Tousignant, Steven Dufour, Frederic Sirois
! Juillet 2016
!======================================================================!
      module MX3DEquationsMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use IOStreamMod
      use BlasAddonsMod
      use ElementMod
      use NodalInterpolationMod
      use VectorialInterpolationMod
      use MatrixMod
      use MeshMod
      use QuadratureMod
      use TimeSchemeMod
      use TransformMod
      use UserDefineMod
      use ServiceFunctionMod
      use MX3DPhysicsMod
      use MX3DHistoryMod
      use MX3DResiduMod
      use TypeExtensionMod
      
      implicit none 

!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
!       type, public :: MXEData 
      type :: MXEData 
      private
! ELEMENT DE REFERENCE
      type(ElementData), pointer                   :: ED       => NULL()

! MAILLLAGE 
      type(MeshData), pointer                      :: MD       => NULL()

! PROPRIETES PHYSIQUES
      type(MXPhysicsData), pointer                 :: PD       => NULL()

! QUADRATURE
      type(QuadratureData), pointer                :: QD       => NULL()

! HISTORY
      type(MXHistoryData), pointer                 :: HD       => NULL()
      
! LES RESIDUS
      type(MX3DResiduWorkspace)                    :: RW

! POUR LA DERIVATION NUMERIQUE 
      double precision                             :: dU       = 0.0d0

! DONNEES DU PROBLEME
      character(len=32)                            :: problem  = ''
      
! STABILISATION
      logical                                   :: mixed       = .false.
      logical                                   :: regularized = .false.
      double precision                          :: rparam      = 0.0d0
      
! PERTE AC
      double precision                             :: ACLOSS   = 0.0d0
      double precision                             :: current  = 0.0d0
           

! APPROCHE WORKSPACE
! INDUCTION MAGNETIQUE
      double precision,dimension(:,:),pointer      :: Bk       => NULL()
      double precision,dimension(:,:),pointer      :: dBkdt    => NULL()

! PERMEABILITE DIFFERENTIELL
      double precision,dimension(:,:,:),pointer    :: muk      => NULL()
      double precision,dimension(:,:,:,:),pointer  :: dmuk     => NULL()

! PARTIE IRREVERSIBLE
      double precision,dimension(:,:),pointer      :: Yk       => NULL()
      double precision,dimension(:,:,:),pointer    :: dYk      => NULL()
      double precision,dimension(:,:,:),pointer    :: Y0       => NULL()
      double precision,dimension(:,:,:),pointer    :: dY0dt    => NULL()

! RESISTIVITE   
      double precision,dimension(:,:,:),pointer    :: rhok     => NULL()       
      double precision,dimension(:,:,:,:),pointer  :: drhok    => NULL()

! CHAMP MAGNETIQUE
      double precision,dimension(:),pointer        :: H        => NULL()    
      double precision,dimension(:,:),pointer      :: Hk       => NULL()
      double precision,dimension(:,:,:),pointer    :: GradHk   => NULL()
      double precision,dimension(:,:),pointer      :: CurlHk   => NULL()
      double precision,dimension(:),pointer        :: dHdt     => NULL()
      double precision,dimension(:,:),pointer      :: dHkdt    => NULL()

! PERTES
      logical,dimension(:),pointer              :: activeMat   => NULL()
      double precision,dimension(:),pointer     :: JouleLoss   => NULL()
      double precision,dimension(:),pointer     :: HystLoss    => NULL()

! INTERPOLANT VECTORIEL
      type(VectInterp)                             :: HVI      
      integer                                      :: nbPsiH   = 0
      double precision,dimension(:,:,:),pointer    :: PsiH     => NULL()
      double precision,dimension(:,:,:),pointer    :: BkPsiH   => NULL()
      double precision,dimension(:,:,:),pointer    :: CurlPsiH => NULL()
      double precision,dimension(:,:,:),pointer :: BkCurlPsiH  => NULL()
      double precision,dimension(:,:,:,:),pointer  :: GradPsiH => NULL()
      double precision,dimension(:,:,:,:),pointer:: BkGradPsiH => NULL()
      
! INTERPOLANT NODALE 
! LES MULTIPLICATEURS DE LAGRANGE
      double precision, dimension(:), pointer      :: L        => NULL()
      type(NodalInterp)                            :: LNI      
      integer                                      :: nbPhiL   = 0
      double precision,dimension(:,:),pointer      :: PhiL     => NULL()
      double precision,dimension(:,:,:),pointer    :: GradPhiL => NULL()
      double precision,dimension(:,:,:),pointer :: BkGradPhiL  => NULL()          
      
! SYSTEME LOCAL
      integer                                      :: NBELDOF
      double precision,dimension(:,:),pointer      :: elMat    => NULL()
      double precision,dimension(:),pointer        :: elRHS    => NULL()
      integer,dimension(:),pointer                 :: elNumbr  => NULL()
      integer                                      :: elNbVert = 0
      double precision,dimension(:,:),pointer      :: elVert   => NULL()
      integer,dimension(:),pointer              :: elVertInd   => NULL()
      integer                                      :: elNbEdge = 0
      double precision,dimension(:),pointer     :: elEdgeSign  => NULL()
      double precision,dimension(3)                :: elDim    = 0.0d0
      double precision,dimension(3,3)              :: BkMat    = 0.0d0      
      
! INTEGRATION EN TEMPS
      logical                                      :: unsteady = .false.
      logical                                      :: adapt    = .false.

! CONNECTION A LA QUADRATURE 3D
      integer                                      :: nbQuad3D = 0
      double precision,dimension(:,:),pointer      :: Quad3D   => NULL()
      double precision,dimension(:),pointer        :: Weight3D => NULL()
      double precision                             :: absJac3D = 0
   
! CONNECTION A LA QUADRATURE 2D   
      integer                                      :: nbQuad2D = 0
      double precision,dimension(:,:),pointer      :: Quad2D   => NULL()
      double precision,dimension(:),pointer        :: Weight2D => NULL()
      double precision                             :: absJac2D = 0
        
! CONNECTION A LA QUADRATURE 1D  
      integer                                      :: nbQuad1D = 0
      double precision,dimension(:,:),pointer      :: Quad1D   => NULL()
      double precision,dimension(:),pointer        :: Weight1D => NULL()
      double precision                             :: absJac1D = 0      
      
! ADIMENSIONALISATION
      double precision,dimension(8)             :: AdimCoeff   = 1.0d0
      
! IMPRESSION      
      logical,dimension(12)                        :: OptVar   = .false.
      
! GESTION D'INITIALISATION
      logical                                   :: INITIALIZED = .false.
      end type MXEData
           
!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
! ! FONCTIONS DE SERVICES INTERNES
      private                                   :: MXEAssemblySetup
      private                                   :: MXEReadSolution
      private                                   :: getElLocalInfo
      private                                   :: FILL0

      contains      

!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXEInitialize
     &  (
     &  MXE, MD, ED, PD, QD, HD, problem, du, precdeg, unsteady, adapt,
     &  mixed, regularized, rparam, OptVar, ProjDim, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)                 :: MXE 
      type(MeshData), pointer, intent(inout)       :: MD
      type(ElementData), pointer, intent(inout)    :: ED
      type(MXPhysicsData), pointer, intent(inout)  :: PD
      type(QuadratureData), pointer, intent(inout) :: QD
      type(MXHistoryData), pointer, intent(inout)  :: HD
      character(len=*), intent(in)                 :: problem
      double precision, intent(in)                 :: du
      integer, intent(in)                          :: precdeg
      logical, intent(in)                          :: unsteady
      logical, intent(in)                          :: adapt
      logical, intent(in)                          :: mixed
      logical, intent(in)                          :: regularized
      double precision, intent(in)                 :: rparam
      integer, intent(out)                         :: ProjDim
      logical, dimension(12), intent(in)           :: OptVar
      integer, intent(out)                         :: err

! VARIABLE(S)
      character(len=16)                            :: HPsiType
      character(len=16)                            :: HPhiType
      character(len=16)                            :: LPhiType  
      integer                                      :: nbElement
      integer                                      :: nbMaterial
      integer                                      :: material
      
      character(len=32)                            :: PQType
      double precision, dimension(MAXPARAM)        :: PQParam
      
      double precision                             :: ti, tf      
      integer                                      :: i, k, e

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: message  = ''
      character(len=CST_BUFFLEN)                   :: from     = ''

! INITIALISATION
      from = 'MXEInitialize'

! VERIFICATION 
      if(MXE%INITIALIZED)then
         err = FAILURE()
         message = 'module deja initialise'
         call WriteErrMessage( err, from, message )
         return
      endif

! PARAMETRE DU PROBLEME
      MXE%problem       = problem
      
! INTEGRATION EN TEMPS
      MXE%unsteady      = unsteady
      MXE%adapt         = adapt
      
! STABILISATION
      MXE%mixed         = mixed
      MXE%regularized   = regularized
      MXE%rparam        = rparam
      
! ADIMENSIONALISATION
      MXE%AdimCoeff = 1.0d0
 
! DERIVATION DE GATEAUX
      MXE%dU = dU

! LES RESIDUS
      call MX3DResiduInitialize( MXE%RW, err )

! CONNECTION AU MAILLAGE 
      if(associated(MD))then 
         if(isMeshInitialized(MD))then 
            MXE%MD => MD
         else
            err = FAILURE()
            message = 'Maillage non initialise'
            call WriteErrMessage( err, from, message )
         endif
      else
         err = FAILURE()
         message = 'Maillage => NULL()'
         call WriteErrMessage( err, from, message )
      endif

! ACQUISITION DES INFORMATIONS SUR LE MAILLAGE
      nbElement  = getMeshNbElement( MD, err )
      nbMaterial = getMeshNbElTag( MD, err )
      
! TAILLE DE LA PROJECTION 
      ProjDim    = getMeshVarNbUnknown( MXE%MD, 'L', err )
      
! CONNECTION A L'ELEMENT DE REFERENCE
      if(associated(ED))then 
         if(isElementInitialized(ED))then 
            MXE%ED => ED
         else
            err = FAILURE()
            message = 'Element non initialise'
            call WriteErrMessage( err, from, message )
         endif
      else
         err = FAILURE()
         message = 'Element => NULL()'
         call WriteErrMessage( err, from, message )
      endif

! CONNECTION AUX DONNEES D'INTEGRATION NUMERIQUE
      if(associated(QD))then
         if(isQuadratureInitialized(QD))then 
            MXE%QD => QD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Quadrature non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Quadrature => NULL()')
      endif

! RECUPERATION DES INFOS NECESSAIRES
      MXE%nbQuad3D = getQuadNbPoint( MXE%QD, 3, err )
      call getQuadPoint( MXE%QD, 3, MXE%Quad3D, err )
      call getQuadWeight( MXE%QD, 3, MXE%Weight3D, err )

      MXE%nbQuad2D = getQuadNbPoint( MXE%QD, 2, err )
      call getQuadPoint( MXE%QD, 2, MXE%Quad2D, err )
      call getQuadWeight( MXE%QD, 2, MXE%Weight2D, err )
      
      MXE%nbQuad1D = getQuadNbPoint( MXE%QD, 1, err )
      call getQuadPoint( MXE%QD, 1, MXE%Quad1D, err )
      call getQuadWeight( MXE%QD, 1, MXE%Weight1D, err )

! ALLOCATION 
      allocate(MXE%Bk(3,MAXQUAD),stat=err)
      if(err==0) allocate(MXE%dBkdt(3,MAXQUAD),stat=err)

      if(err==0) allocate(MXE%muk(3,3,MAXQUAD),stat=err)
      if(err==0) allocate(MXE%dmuk(3,3,3,MAXQUAD),stat=err)

      if(err==0) allocate(MXE%Yk(3,MAXQUAD),stat=err)               
      if(err==0) allocate(MXE%dYk(3,3,MAXQUAD),stat=err)            
      
      if(err==0) allocate(MXE%rhok(3,3,MAXQUAD),stat=err)
      if(err==0) allocate(MXE%drhok(MAXNBELDOF,3,3,MAXQUAD),stat=err)

      if(err==0) allocate(MXE%H(MAXNBELDOF),stat=err)
      if(err==0) allocate(MXE%Hk(3,MAXQUAD),stat=err)
      if(err==0) allocate(MXE%GradHk(3,3,MAXQUAD),stat=err)
      if(err==0) allocate(MXE%CurlHk(3,MAXQUAD),stat=err)
      
      if(err==0) allocate(MXE%dHdt(MAXNBELDOF),stat=err)
      if(err==0) allocate(MXE%dHkdt(3,MAXQUAD),stat=err)

      if(err==0) allocate(MXE%activeMat(nbMaterial),stat=err)
      if(err==0) allocate(MXE%JouleLoss(nbMaterial),stat=err)
      if(err==0) allocate(MXE%HystLoss(nbMaterial),stat=err)

      if(err==0) allocate(MXE%L(MAXNBELDOF),stat=err)
      
      if(err==0) allocate(MXE%elVertInd(MAXNBELDOF), stat=err)
      if(err==0) allocate(MXE%elVert(3,MAXNBELDOF), stat=err)
      if(err==0) allocate(MXE%elNumbr(MAXNBELDOF), stat=err)
      if(err==0) allocate(MXE%elEdgeSign(MAXNBELDOF),stat=err)

! LE SYSTEME ELEMENTAIRE
! LA MATRICE
      if(err==0) allocate(MXE%elMat(MAXNBELDOF,MAXNBELDOF), stat=err)

! LE MEMBRE DE DROITE
      if(err==0) allocate(MXE%elRHS(MAXNBELDOF), stat=err)
      
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'MXEInitialize')
         return
      endif

! ALLOCATION DES TABLES NECESSAIRE POUR LA CONSTRUCTION DES RESIDUS
! CORRESPONANCE SYSTEME GLOBAL-LOCAL
      MXE%elNbVert = getElNbVert( MXE%ED, err ) 
      MXE%elNbEdge = getElNbEdge( MXE%ED, err )
      MXE%NBELDOF  = getVarNBELDOF( MXE%ED, '', err )
          
! INITIALISATION DES INTERPOLANTS
      if( getVarDOF( MXE%ED, 'H', err ) > 0 )then 
         HPsiType = getVarInterpType( MXE%ED, 'H', err )      
         call newVI( MXE%HVI, MXE%Quad3D, MXE%nbQuad3D, HPsiType, err )
      endif
      
! INITIALISATION DE L'INTERPOLANT
      if(getVarDOF(MXE%ED,'L',err) > 0)then 
         LPhiType = getVarInterpType( MXE%ED, 'L', err )
         call newNI( MXE%LNI, MXE%Quad3D, MXE%nbQuad3D, LPhiType, err )
      endif

! DOIT ETRE A LA FIN DES ALLOCATION
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

! CONNECTION A LA STRUCTURE D'HISTORIQUE
      if(associated(HD))then 
         if(isMXHistoryInitialized(HD))then 
            MXE%HD => HD
         else
            err     = FAILURE()
            message = 'Donnees de l''historique non initialisees'
            call WriteErrMessage( err, from, message )
         endif
      else
         err = FAILURE()
         message = 'History => NULL()'
         call WriteErrMessage( err, from, message )
      endif

! CONNECTION A LA STRUCTURE DES DONNEES PHYSIQUES
      if(associated(PD))then 
         if(isMXPhysicsInitialized(PD))then 
            MXE%PD => PD
         else
            err     = FAILURE()
            message = 'Donnees physiques non initialisees'
            call WriteErrMessage( err, from, message )
         endif  

!   INITIALISATION DES MATERIAUX
         MXE%activeMat = .false.

         do e = 1, nbElement
            material = getMeshElTag( MD, e, err )

      ! UTILISATION DU NUMERO DE MATERIAU
            if( .not. MXE%activeMat(material) )then
               MXE%activeMat(material) = .true.

         ! LA PERMEABILITE
               call PhysicalQuantity( 'MU', material, PQType, PQParam )
               call MXPhysicsSet( PD, 'MU', material, PQType, PQParam,
     &            err )

         ! LA RESISTIVITE
               call PhysicalQuantity( 'RHO', material, PQType, PQParam )
               call MXPhysicsSet( PD, 'RHO', material, PQType, PQParam,
     &            err)

            endif
         enddo         
      else
         err = FAILURE()
         message = 'Donnees physiques => NULL()'
         call WriteErrMessage( err, from, message )
      endif

! INITIALISATION DE L'HISTORIQUE LOCAL
      if( useHistory(HD) )then
         do e = 1, nbElement
            material = getMeshElTag( MD, e, err )
            if( isRecording(HD,material) )then
               call InitializeElHist( HD, material, e, err )
            endif
         enddo

   ! ALLOCATION POUR LE CALCUL DE LA DERIVEE TEMPORELLE
         allocate(MXE%Y0(nbElement,3,MXE%nbQuad3D),stat=err)
         if(err==0) 
     &   allocate(MXE%dY0dt(nbElement,3,MXE%nbQuad3D),stat=err)
         if(err /= 0) then 
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
   ! INITIALISATION
         MXE%Y0      = 0.0d0
         MXE%dY0dt   = 0.0d0

      endif

! IMPRESSION DES VARIABLES OPTIONNELLES
      MXE%OptVar = .false.
      MXE%OptVar = OptVar
      
      if(MXE%OptVar(1))then 
         call AddMeshOptional( MXE%MD,'CURLH1', err )
         call AddMeshOptional( MXE%MD,'CURLH2', err )
         call AddMeshOptional( MXE%MD,'CURLH3', err )
      endif
      
      if(MXE%OptVar(2))then 
         call AddMeshOptional( MXE%MD, 'B1', err )
         call AddMeshOptional( MXE%MD, 'B2', err )
         call AddMeshOptional( MXE%MD, 'B3', err )
      endif
      
      if(MXE%OptVar(3))then 
         call AddMeshOptional(MXE%MD, 'MATERIAL', err )
      endif
     
      MXE%INITIALIZED   = .true.     
     
      err = OK()

      return
      end subroutine MXEInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isMXEInitialize(MXE)
      implicit none
! ARGUMENT(S)
      type(MXEData), intent(in)                 :: MXE

      isMXEInitialize = MXE%INITIALIZED
      return
      end function isMXEInitialize     
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine MXEFinalize(MXE,err)
      implicit none
! ARGUMENT(S)
      type(MXEData), intent(inout)              :: MXE
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MXE%INITIALIZED)then
         err = OK()
         return
      endif
      
      call delVI(MXE%HVI, err)
      call delNI(MXE%LNI, err)
      
      nullify(MXE%ED)
      nullify(MXE%MD)
      nullify(MXE%PD)
      nullify(MXE%QD)
      nullify(MXE%HD)
      
      nullify(MXE%Quad3D)
      nullify(MXE%Weight3D)
      nullify(MXE%Quad2D)
      nullify(MXE%Weight2D)
      nullify(MXE%Quad1D)
      nullify(MXE%Weight1D)

      nullify(MXE%PsiH) 
      nullify(MXE%BkPsiH)      
      nullify(MXE%GradPsiH)
      nullify(MXE%BkGradPsiH)
      nullify(MXE%CurlPsiH)
      nullify(MXE%BkCurlPsiH)
      
      nullify(MXE%GradPhiL)
      nullify(MXE%BkGradPhiL)

! DESALLOCATION 
      deallocate(MXE%Bk)
      deallocate(MXE%dBkdt)

      deallocate(MXE%muk)
      deallocate(MXE%dmuk)

      deallocate(MXE%Yk)
      deallocate(MXE%dYk)

      if( associated(MXE%Y0) )    deallocate(MXE%Y0)
      if( associated(MXE%dY0dt) ) deallocate(MXE%dY0dt)

      deallocate(MXE%rhok)
      deallocate(MXE%drhok)

      deallocate(MXE%H)
      deallocate(MXE%Hk)
      deallocate(MXE%GradHk)
      deallocate(MXE%CurlHk)   
      deallocate(MXE%dHdt)
      deallocate(MXE%dHkdt)

      deallocate(MXE%activeMat)
      deallocate(MXE%JouleLoss)
      deallocate(MXE%HystLoss)

      deallocate(MXE%L)   
      deallocate(MXE%elVertInd)
      deallocate(MXE%elVert)
      deallocate(MXE%elNumbr)
      deallocate(MXE%elEdgeSign)
      deallocate(MXE%elMat)
      deallocate(MXE%elRHS)
      
      nullify(MXE%Bk)
      nullify(MXE%dBkdt)

      nullify(MXE%muk)
      nullify(MXE%dmuk)

      nullify(MXE%Yk)
      nullify(MXE%dYk)

      nullify(MXE%Y0)
      nullify(MXE%dY0dt)

      nullify(MXE%rhok)
      nullify(MXE%drhok) 
      
      nullify(MXE%H)
      nullify(MXE%Hk)
      nullify(MXE%GradHk)
      nullify(MXE%CurlHk)   
      nullify(MXE%dHdt)
      nullify(MXE%dHkdt)

      nullify(MXE%activeMat)
      nullify(MXE%JouleLoss)
      nullify(MXE%HystLoss)
      nullify(MXE%L)

      nullify(MXE%elVertInd)
      nullify(MXE%elVert)
      nullify(MXE%elNumbr)
      nullify(MXE%elEdgeSign)
      nullify(MXE%elMat)
      nullify(MXE%elRHS)
      
! LES RESIDUS
      call MX3DResiduFinalize(MXE%RW,err)  
      
      MXE%INITIALIZED = .false.

      err = OK()
      return
      end subroutine MXEFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectCurrentAssembly
     &  ( MXE, time, SOL, buildMat, PERM, AMat, PMat, RHS, err )
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)                 :: MXE
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
      logical, intent(in)                          :: buildMat
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: i            = 0
      integer                                   :: idum         = 0 
      integer                                   :: e            = 0
      integer                                   :: k            = 0
      integer                                   :: m            = 0
      integer                                   :: n            = 0
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0
      integer                                   :: pnumi        = 0
      integer                                   :: pnumj        = 0

      integer, dimension(5)                     :: IData       = 0
      integer, dimension(:), pointer            :: INumbr      => NULL()
      integer                                   :: INbNode     = 0 
      integer                                   :: INbData     = 0

      integer                                   :: AMatDim     = 0
      
      integer, dimension(:,:), pointer          :: SurfElTag   => NULL()
      integer, dimension(:), pointer            :: IDataList   => NULL()
      integer, dimension(:), pointer            :: IFlag       => NULL()

      type(VectInterp)                          :: HVI
      double precision,dimension(:,:,:),pointer :: BkCurlPsiH  => NULL()
      double precision, dimension(:,:), pointer :: Coord       => NULL()
      double precision, dimension(:,:), pointer :: Quad2D3D    => NULL()
      double precision, dimension(:), pointer   :: NxCurlH     => NULL()
      double precision, dimension(3,3)          :: triaVert
      double precision, dimension(3,4)          :: tetraVert
      double precision                          :: AreaJac
      double precision                          :: jac
      character(len=16)                         :: HPsiType
      integer                                   :: nbPsiH
      integer                                   :: tag
      integer                                   :: flag
      double precision                          :: Ix
      double precision, dimension(16)           :: Ic
      double precision, dimension(3)            :: Nx

! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE IDEE QUE J'AI POUR 
! LE MOMENT.

! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! GLOBALE.

! RECCUPERATION DE DONNEES DU MAILLAGE
      AMatDim    = getColDim(AMat)
      INbNode    = getMeshVarNbDOF(MXE%MD, 'I', err)
      INbData    = GetMeshCurrentNbData(MXE%MD)

      call getMeshVarNumbr(MXE%MD, 'I', INumbr, err)
      call getMeshCoord(MXE%MD, Coord, err)
      
      call getMeshSurfElTag(MXE%MD, SurfElTag, err)
      call getMeshCurrentData(MXE%MD, IDataList, err)
      call getMeshCurrentFlag(MXE%MD, IFlag, err)

! ALLOCATION
      HPsiType = getVarInterpType(MXE%ED,'H',err)

      allocate(Quad2D3D(3,MXE%nbQuad2D), stat=err)
      if(err==0) call newVI(HVI, Quad2D3D, MXE%nbQuad2D, HPsiType, err)
      nbPsiH = getNbVI(HVI)
      
      if(err == 0) allocate(NxCurlH(nbPsiH), stat=err)
      if(err/=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'CurrentAssembly')
         return
      endif
      Ic      = 0.0d0

      do m = 1, INbData
! LECTURE DES DONNEES 
         IData = SurfElTag(1:5,IDataList(m))
         triaVert(:,1) = Coord(:,IData(1))
         triaVert(:,2) = Coord(:,IData(2))
         triaVert(:,3) = Coord(:,IData(3))
         e    = IData(4)
         tag  = IData(5)
         flag = IFlag(m)

! RECCUPERATION DES INFORMATIONS DE L'ELEMENT E
         call getElLocalInfo( MXE, e, jac, err )

! PREPARATION DE L'INTEGRATION
         tetraVert = MXE%elVert(1:3,1:4)
         AreaJac   = AreaJacobian(triaVert)

! TRANSFERE DES POINTS DE Quad DU TRIANGLE DE REFERENCE DANS LE 
! TETRAEDRE DE REFERENCE ET EVALUATION DES FONCTIONS TESTS EN CES 
! POINTS.
         call coord2DCoord3D
     &   (
     &   MXE%Quad2D, MXE%nbQuad2D, triaVert, tetraVert, Quad2D3D, err
     &   )
         call evalVICurl(HVI, Quad2D3D, MXE%nbQuad2D, err)
         
! TRANSFORMATION DES INTERPOLANTS
         MXE%elEdgeSign(1:MXE%elNbEdge) = 
     &   EdgeVectSign(MXE%ED,MXE%elVertInd)
     
         call evalBkVICurl(MXE%HVI, MXE%BkMat, MXE%elEdgeSign, err)
         call getBkVICurl(MXE%HVI, BkCurlPsiH, err)        
         
         Ix = Current(tag, time, Nx, idum)
         Ic(flag) = Ix
! INTEGRATION
         NxCurlH = 0.0d0
         do k = 1, MXE%nbQuad2D
            NxCurlH(1:nbPsiH) = NxCurlH(1:nbPsiH)
     &                       + (Nx(1)*BkCurlPsiH(1:nbPsiH,1,k)
     &                       +  Nx(2)*BkCurlPsiH(1:nbPsiH,2,k)
     &                       +  Nx(3)*BkCurlPsiH(1:nbPsiH,3,k))
     &                       * MXE%Weight2D(k)
         enddo
         NxCurlH(1:nbPsiH) = NxCurlH(1:nbPsiH)*AreaJac
                  
! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = INumbr(flag)
         pnumi = PERM(numi)

! AJOUT DE KDU ET KDUT AU SYSTEME GLOBAL
         do n = 1, nbPsiH
            numj  = MXE%elNumbr(n)

            if(numj <= AMatDim)then
               pnumj = PERM(numj)
               
               if(buildMat)then
                  call addMat(AMat, pnumi, pnumj, NxCurlH(n), err)
                  if(err /= OK()) stop
                  
                  call addMat(AMat, pnumj, pnumi, NxCurlH(n), err)
                  if(err /= OK()) stop
               endif 

               RHS(pnumj) = RHS(pnumj) - SOL(numi)*NxCurlH(n)
            endif
            RHS(pnumi) = RHS(pnumi) - SOL(numj)*NxCurlH(n)
         enddo 
      enddo 

      MXE%current = 0.0d0
      do m = 1, INbNode
! IMPOSITION DES COURRANTS
         numi  = INumbr(m)
         pnumi = PERM(numi)
         RHS(pnumi) = RHS(pnumi) + Ic(m)
         MXE%current = MXE%current + Ic(m)
      enddo

      deallocate(Quad2D3D)
      nullify(Quad2D3D)

      deallocate(NxCurlH)
      nullify(NxCurlH)

      call delVI(HVI, err)

      err = OK()

      return
      end subroutine VectCurrentAssembly  
!======================================================================!
!                                                                      !
!======================================================================!

!                     DEFINITION DES PROBLEMES                         !

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXEAssemblySetup
     &  ( MXE, e, time, SOL, dSOLdt, SOLCj, PERM, diff, dSOL, err )
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)                 :: MXE
      integer, intent(in)                          :: e
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
      double precision, dimension(:), intent(in)   :: dSOLdt
      double precision, intent(in)                 :: SOLCj
      integer, dimension(:), intent(in)            :: PERM
      logical, intent(in)                          :: diff
      double precision, dimension(:), intent(inout):: dSOL 
      integer, intent(out)                         :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: j 
      integer                                   :: n
      integer                                   :: k
      integer                                   :: material
      integer                                   :: idum
      integer                                   :: LBND, UBND
      integer                                   :: HNBELDOF
      integer                                   :: HiNBELDOF
      integer                                   :: LNBELDOF
      integer                                   :: NBELDOF
      double precision                          :: jac
      
! COEFFICIENTS D'ADIMENSIONALISATION
      double precision, dimension(16)           :: A

! VERIFICATION
      if(.not. MXE%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'MXEAssemblySetup')
         return
      endif 

! PREPARATION DES DONNEES DE MXE POUR LES CALCULS SUR LE E-IEME ELEMENT

! RECUPERATION DES INFORMATIONS LOCALES  
      call getElLocalInfo( MXE, e, jac, err )

! POUR L'INTEGRATION NUMERIQUE
      MXE%absJac3D = abs(jac)

      NBELDOF  = getVarNBELDOF(MXE%ED,'',err) 

! CALCULE DE LA TAILLE DE L'ELEMENT E
      call elDimension(MXE%ED, MXE%elVert, MXE%elDim, err)

!                     PREPARATION DES VARIABLES
      
!----------------------------------------------------------------------!
!                       LE CHAMP MAGNETIQUE (VECTORIEL)
      if(getVarDOF(MXE%ED, 'H', err) > 0)then  

! L'ORIENTATION DES ARRETES
         MXE%elEdgeSign(1:MXE%elNbEdge) = 
     &      EdgeVectSign( MXE%ED, MXE%elVertInd )

! NOMBRE DE DDL
         HNBELDOF = getVarNBELDOF(MXE%ED,'H',err)

! LES COEFFICIENTS 
         call getElVarCoef( MXE%ED, 'H', MXE%elNumbr, SOL,MXE%H, err )
         
! TRANSFORMATION DES INTERPOLANTS
         call evalBkVI( MXE%HVI, MXE%BkMat, MXE%elEdgeSign, err )
!          call evalBkVIGrad(MXE%HVI, MXE%BkMat, MXE%elEdgeSign, err)
         call evalBkVICurl( MXE%HVI, MXE%BkMat, MXE%elEdgeSign, err )

         call getBkVI( MXE%HVI, MXE%BkPsiH, err )
!          call getBkVIGrad(MXE%HVI, MXE%BkGradPsiH, err)
         call getBkVICurl( MXE%HVI, MXE%BkCurlPsiH, err )

         MXE%nbPsiH = getNbVI( MXE%HVI )

! CAS TRANSITOIRE
         if(MXE%unsteady)then
            call getElVarCoef( MXE%ED, 'H', MXE%elNumbr, dSOLdt, 
     &         MXE%dHdt, err )

! INTERPOLATION DE LA DERIVEE 
            call InterpBkVI( MXE%HVI, MXE%dHdt, MXE%dHkdt, err )
         endif

! INTERPOLATION DE h EN TOUT POINT DE Quad
         call InterpBkVI( MXE%HVI, MXE%H, MXE%Hk, err )

! INTERPOLATION DE CURLH EN TOUT POINT DE Quad
         call InterpBkVICurl( MXE%HVI, MXE%H, MXE%CurlHk, err )
      endif
      
!----------------------------------------------------------------------!
!                   LES MULTIPLICATEURS DE LAGRANGE
      if( getVarDOF( MXE%ED, 'L', err ) > 0)then           
         LNBELDOF = getVarNBELDOF( MXE%ED, 'L', err )
! LES COEFFICIENTS 
         call getElVarCoef( MXE%ED, 'L', MXE%elNumbr, SOL, MXE%L, err )

! TRANSFORMATION DES INTERPOLANTS
         call getNI( MXE%LNI, MXE%PhiL, err )
         call evalBkNIGrad( MXE%LNI, MXE%BkMat, err )
         call getBkNIGrad( MXE%LNI, MXE%BkGradPhiL, err )
         MXE%nbPhiL = getNbNI( MXE%LNI )
      endif      
      
!----------------------------------------------------------------------!
!                       PRORIETES PHYSIQUES 

      material = getMeshElTag( MXE%MD, e, err )

! LA PERMEABILITE
      call MXPermeability( MXE%PD, material, e, MXE%nbQuad3D, MXE%Hk, 
     &   MXE%muk, MXE%dmuk, diff, err )

! L'IRREVERSIBILITE
      call MXIrreversibility( MXE%PD, material, e, MXE%nbQuad3D, MXE%Hk, 
     &   MXE%Yk, MXE%dYk, diff, err )

! LA RESISTIVITE
      call MXResistivity( MXE%PD, material, MXE%nbPsiH, MXE%nbQuad3D,
     &   MXE%HVI, MXE%Hk, MXE%CurlHk, MXE%rhok, MXE%drhok, diff, err )

! REMISE A ZERO DE LA MATRICE ET DU MEMBRE DE DROITE ELEMENTAIRE  
      do i = 1, NBELDOF
         call DZEROS( NBELDOF, MXE%elMat(1:NBELDOF,i) )
      enddo
      call DZEROS( NBELDOF, MXE%elRHS )

      err = OK()
      return
      end subroutine MXEAssemblySetup
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  VectEddyCurrent
     &  ( MXE, time, e, SOLCj, buildmat, diff, err )
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)              :: MXE
      double precision, intent(in)              :: time
      integer, intent(in)                       :: e
      double precision, intent(in)              :: SOLCj
      logical, intent(in)                       :: buildMat
      logical, intent(in)                       :: diff
      integer, intent(out)                      :: err


! CONSTRUCTION DE LA MATRICE ELEMENTAIRE 
      call VectCurlCurlH
     &  (
     &  MXE%RW, MXE%ED, MXE%AdimCoeff(2), MXE%H, MXE%BkCurlPsiH, 
     &  MXE%CurlHk, MXE%nbPsiH, MXE%rhok, MXE%drhok, MXE%nbQuad3D, 
     &  MXE%Weight3D, MXE%absJac3D, buildMat, diff, MXE%elMat, 
     &  MXE%elRHS, err
     &  )
     
! STABILISATIONS
! NOTE : LES FORMULATIONS POUR LES PROBLEMES STATIONNAIRES N'INCLUENT
!        PAS L'HYSTERESIS
      if(MXE%mixed)then
         call VectMixedH
     &   (
     &   MXE%RW, MXE%ED, MXE%AdimCoeff(3), MXE%H, MXE%BkPsiH, MXE%Hk, 
     &   MXE%nbPsiH, MXE%L, MXE%BkGradPhiL, MXE%nbPhiL, MXE%muk, 
     &   MXE%dmuk,  MXE%nbQuad3D, MXE%Weight3D, MXE%absJac3D, buildMat, 
     &   diff, MXE%elMat, MXE%elRHS, err
     &   )
      endif
      
      if(MXE%regularized)then
         call VectRegularizedH
     &   (
     &   MXE%RW, MXE%ED, MXE%H, MXE%BkPsiH, MXE%nbPsiH, MXE%rparam, 
     &   MXE%nbQuad3D, MXE%Weight3D, MXE%absJac3D, buildMat, diff, 
     &   MXE%elMat, MXE%elRHS, err
     &   )
      endif

! LE TERME TRANSITOIRE
      if(MXE%unsteady) then

   ! LA DERIVEE TEMPORELLE DE B
      call MXETimeDiffBk( MXE, e, SOLCj, MXE%dHkdt, MXE%muk, MXE%Yk,
     &   MXE%dBkdt, err )

         call VectMassH
     &   (
     &   MXE%RW, MXE%ED, MXE%AdimCoeff(1), MXE%BkPsiH, MXE%nbPsiH,
     &   SOLCj, MXE%Hk, MXE%muk, MXE%dmuk, MXE%dYk, MXE%dBkdt,
     &   MXE%nbQuad3D, MXE%Weight3D, MXE%absJac3D, buildMat, diff,
     &   MXE%elMat, MXE%elRHS, err
     &   )   

      endif

      err = OK()
      return
      end subroutine VectEddyCurrent
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXEAssembly
     &  ( MXE, time, SOL, dSOLdt, SOLCj, pkrylov, diff, buildMat, PERM,
     &    AMat, PMat, dSOL, RHS, err )
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)                 :: MXE
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(inout):: SOL
      double precision, dimension(:), intent(in)   :: dSOLdt
      double precision, intent(in)                 :: SOLCj
      logical, intent(in)                          :: pkrylov
      logical, intent(in)                          :: diff
      logical, intent(in)                          :: buildMat
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat
      double precision, dimension(:), intent(inout):: dSOL
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: e            = 0
      integer                                   :: m            = 0
      integer                                   :: n            = 0
      integer                                   :: k            = 0 
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0

      integer                                   :: LNBELDOF
      integer                                   :: ANBELDOF
      integer                                   :: NBELDOF
      integer                                   :: nbUnknown
      integer                                   :: nbElement

!       double precision                          :: ti, tf
      integer                                   :: LBND, UBND

! ACQUISITION D'INFORMATION 
! MODULE MESH
      nbElement = getMeshNbElement(MXE%MD, err)
      nbUnknown = getColDim(AMat)

      if(pkrylov) nbUnknown = getColDim(PMat)

! MODULE ELEMENT
      NBELDOF  = getVarNBELDOF(MXE%ED,'',err)
      LNBELDOF = getVarNBELDOF(MXE%ED,'L',err)
      ANBELDOF = NBELDOF - LNBELDOF 

! INITIALISATION
      call DZEROS(nbUnknown,RHS)

      if(buildMat) then
         call zerosMat(AMat)
      endif
      MXE%ACLOSS = 0.0d0

! ASSEMBLAGE
      do e = 1, nbElement
! INITIALISATION DES DONNES LOCALES
         call MXEAssemblySetup( MXE, e, time, SOL, dSOLdt, SOLCj, PERM,
     &      diff, dSOL, err )  

! CONSTRUCTION DU SYSTEME ELEMENTAIRE
         select case(trim(MXE%problem))
         case ('VECT_EDDY_CURRENT')
            call VectEddyCurrent(MXE, time, e, SOLCj, buildmat, diff,
     &         err)
            
         case default 
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'MXEAssembly','Probleme inconnu')
            return
         end select
         
! ON ASSEMBLE LE TOUT
! ASSEMBLAGE POUR LES METHODES PROJETEES
         if(buildMat .and. pkrylov) then
! ON ASSEMBLE QUE LES TERMES QUI NE SONT PAS DES ZEROS LOGIQUES
            do m = 1, NBELDOF
               numi = MXE%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + MXE%elRHS(m)
                  do n = 1, ANBELDOF
                     numj = MXE%elNumbr(n)
                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        if(m <= ANBELDOF) then
                           call addMat
     &                     (
     &                     AMat, numi, numj, MXE%elMat(m,n), err
     &                     )
                        else
                           call addMat
     &                     (
     &                     PMat, numi, numj, MXE%elMat(m,n), err
     &                     )
                        endif
                        if(err/=OK()) STOP
                     endif 
                  enddo
               endif
            enddo
! ASSEMBLAGE POUR LES METHODES DIRECTES ET ITERATIVES
         elseif(buildMat) then
! ON ASSEMBLE QUE LES TERMES QUI NE SONT PAS DES ZEROS LOGIQUES
            do m = 1, NBELDOF
               numi = MXE%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + MXE%elRHS(m)
                  do n = 1, NBELDOF
                     numj = MXE%elNumbr(n)
                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        call addMat
     &                  (
     &                  AMat, numi, numj, MXE%elMat(m,n), err
     &                  )
                        if(err /= OK()) STOP
                     endif 
                  enddo
               endif
            enddo

         else
! ICI ON ASSEMBLE SEULEMENT LE MEMBRE DE DROITE
            do m = 1, NBELDOF
               numi = MXE%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + MXE%elRHS(m)
               endif
            enddo
         endif
      enddo
      
! PROJECTION POUR LES METHODES PROJETEES
      if(buildMat)then
         if(pkrylov) then
            nbUnknown = getColDim(AMat)
            do i = 1, nbUnknown
               call addMat(PMat, i, i, 1.0d0, err)
               if(err/=OK()) STOP
            enddo

            if(isMatStorage(AMat,'DCRS').or.
     &         isMatStorage(AMat,'DCCS'))then
               do i = 1, nbUnknown
                  call addMat(AMat, i, i, 0.0d0, err)
                  if(err/=OK()) STOP
               enddo
            endif

            if(isMatStorage(PMat,'DCRS').or.
     &         isMatStorage(PMat,'DCCS'))then
               nbUnknown = getColDim(PMat)
               do i = 1, nbUnknown
                  call addMat(PMat, i, i, 0.0d0, err)
                  if(err/=OK()) STOP
               enddo
            endif
   ! POUR L'UTILISATION DE PRECONDITIONNEURS POUR LES METHODES ITERATIVES
         elseif(isMatStorage(AMat,'DCRS').or.
     &          isMatStorage(AMat,'DCCS'))then
            nbUnknown = getColDim(AMat)
            do i = 1, nbUnknown
               call addMat(AMat, i, i, 0.0d0, err)
               if(err/=OK()) STOP
            enddo
         endif
      endif

   ! CONTRAINTE DE COURANTS
      if(isCurrent(MXE%MD))then
         select case(trim(MXE%problem))
         case ('VECT_EDDY_CURRENT')
            call VectCurrentAssembly
     &      (
     &      MXE, time, SOL, buildMat, PERM, AMat, PMat, RHS, err
     &      )
         end select
      endif
      
      err = OK()
      return
      end subroutine MXEAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXEWriteSolution
     &  ( MXE, filename, maxTimeStep, iterNb, time, dt, SOL, dSOLdt,
     &    SOLCj, err, restart )
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)                 :: MXE
      character(len=*), intent(in)                 :: filename
      integer, intent(in)                          :: maxTimeStep
      integer, intent(in)                          :: iterNb
      double precision, intent(in)                 :: time
      double precision, intent(in)                 :: dt
      double precision, dimension(:), intent(in)   :: SOL
      double precision, dimension(:), intent(in)   :: dSOLdt
      double precision, intent(in)                 :: SOLCj
      integer, intent(out)                         :: err
      logical, optional                            :: restart
      
! VARIABLE(S)
      integer                                   :: i, j, k, e
      integer                                   :: nbElement
      integer                                   :: nbMaterial
      integer                                   :: elNbVert
      double precision, dimension(:,:), pointer :: elcoord      =>NULL()
      character(len=CST_BUFFLEN)                :: filename_ext = ''
      integer                                   :: nbDOF
      integer                                   :: nbOpt
      integer                                   :: nbOptDOF
      type(NodalInterp)                         :: P1DNI
      double precision, dimension(:,:), pointer :: Psi
      integer                                   :: nbPsi
      double precision                          :: jac
      integer                                   :: idum
      
! ATTENTION ICI J'UTILISE LE FAIT QUE JE SAIS QUE P1DISC A 4 FONCTIONS
! D'INTERPOLATION. CE N'EST PAS PROPRE COMME FACON DE FAIRE, MAIS CA 
! EVITE D'ALLOUER.
      double precision, dimension(10)           :: ProjMat
      double precision, dimension(4)            :: ProjVar
      double precision, dimension(4)            :: RHS
      double precision, dimension(4,4)          :: PsiVert
      double precision, dimension(4)            :: Coeff
      double precision                          :: a,b,c
      integer                                   :: material
 
! ALLOCATION
      call newNI(P1DNI,MXE%Quad3D,MXE%nbQuad3D,'P1DISC',err)
      call getNI(P1DNI, Psi, err)
      nbPsi = getNBNI(P1DNI)
      
! INITIALISATION
      call getElCoord(MXE%ED,elCoord,err)
      PsiVert(1,1:4)   = 1.0d0
      PsiVert(2:4,1:4) = elCoord(1:3,1:4) - 0.25d0 
      
! ATTRIBUTION DU NOM DE FICHIER
      filename_ext = trim(filename)
      
      if(iterNb >= 0) then 
         filename_ext = trim(filename_ext)//'_'
      else 
         filename_ext = trim(filename_ext)//'_err_'
      endif
 
      filename_ext = trim(filename_ext)//
     &   trim( FILL0( iterNb, maxTimeStep ) )

! GESTION DU REDEMARRAGE
      idum = iterNb
      if(present(restart))then
         if(restart) idum = mod(iterNb,2)
      endif      
      filename_ext = trim(filename_ext)//trim(itoaF95(abs(idum))) 
      filename_ext = trim(filename_ext)//'.sol'
      
! ECRITURE DU FICHIER DE REDEMARRAGE
      if(present(restart))then 
         if(restart)then 
            write(IOS_STDOUT,'(a)') 
     &      "Ecriture de la solution de redemarrage"
         else
            write(IOS_STDOUT,'(a)') "Ecriture de la solution"
         endif
      else
         write(IOS_STDOUT,'(a)') "Ecriture de la solution"
      endif

      open(unit=IOS_SOL, file=trim(filename_ext), action='write')
      write(IOS_SOL, '(i0)')      iterNb
      
! LES DDLS
      nbDOF = getMeshNbDOF(MXE%MD, err)
      write(IOS_SOL, '(i0)') nbDOF
           
! GESTION DU REDEMARRAGE
      nbOptDOF = GetMeshNbOptDOF(MXE%MD)
      if(present(restart))then
         if(restart) nbOptDOF = 0
      endif
      write(IOS_SOL, '(i0)') nbOptDOF

! LES VARIABLES ESSENTIELLES 
      if(nbDOF > 0) then 
         do i = 1, nbDOF
           write(IOS_SOL,'(E23.16)') SOL(i)
         enddo
      endif


! LES VARIABLES OPTIONNELLES

! GESTION DU REDEMARRAGE
      nbOpt = getMeshNbOptional(MXE%MD)
      if(present(restart))then
         if(restart) nbOpt = 0
      endif

      if( nbOpt > 0 )then
   ! CONSTRUCTION DE LA MATRICE DE PROJECTION
         a       =  1.0d0/6.0d0
         b       =  1.0d0/160.d0
         c       = -1.0d0/480.0d0
        
         ProjMat = (/a, 0.0d0, b, 0.0d0, c, b, 0.0d0, c, c, b/)
         call DLLTFACTORIZE(4,ProjMat,err)
         
   ! RECUPERATION DE DONNEES         
         elNbVert   = getElNbVert( MXE%ED, err )
         nbElement  = getMeshNbElement( MXE%MD, err)
         nbMaterial = getMeshNbElTag( MXE%MD, err )

   ! INITIALISATION DES PERTES
         MXE%JouleLoss(1:nbMaterial) = 0.0d0
         MXE%HystLoss(1:nbMaterial)  = 0.0d0

   ! BOUCLE SUR LES ELEMENTS
         do e = 1, nbElement

      ! RECUPERATION DU MATERIAUX
            material = getMeshElTag(MXE%MD, e, err)

      ! RECUPERATION DES INFORMATIONS LOCALES
            call getElLocalInfo( MXE, e, jac, err )

      ! POUR L'INTEGRATION NUMERIQUE
            MXE%absJac3D = abs(jac)
            
      ! LE CHAMP MAGNETIQUE (VECTORIEL)
            if(getVarDOF(MXE%ED, 'H', err) > 0)then

      ! L'ORIENTATION DES ARRETES
               MXE%elEdgeSign(1:MXE%elNbEdge) = 
     &            EdgeVectSign( MXE%ED, MXE%elVertInd )

         ! LES COEFFICIENTS 
               call getElVarCoef(MXE%ED,'H',MXE%elNumbr,SOL,MXE%H,err)

         ! TRANSFORMATION DES INTERPOLANTS
               call evalBkVI(MXE%HVI, MXE%BkMat, MXE%elEdgeSign, err)
               call evalBkVICurl(MXE%HVI, MXE%BkMat, MXE%elEdgeSign,
     &            err)

               MXE%nbPsiH = getNbVI(MXE%HVI)

         ! INTERPOLATION DE h EN TOUT POINT DE Quad
               call InterpBkVI(MXE%HVI, MXE%H, MXE%Hk, err)

         ! INTERPOLATION DE CURLH EN TOUT POINT DE Quad
               call InterpBkVICurl(MXE%HVI,MXE%H,MXE%CurlHk,err)

         ! INTERPOLATION DE LA DERIVEE 
               if( MXE%unsteady )then
                  call getElVarCoef( MXE%ED, 'H', MXE%elNumbr, dSOLdt,
     &               MXE%dHdt, err )

                  call InterpBkVI( MXE%HVI, MXE%dHdt, MXE%dHkdt, err )
               endif

            endif

        
! PROJECTION ET ECRITURE DES VARIABLES OPTIONNELLES            
      ! LA DENSITE DE COURANT
            if(MXE%OptVar(1))then 
   ! COMPOSANTE 1            
      ! INTEGRATION
               RHS = 0.0d0
               do k = 1,MXE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + MXE%CurlHk(1,k)*Psi(1:4,k)*MXE%Weight3D(k)
               enddo
            
      ! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
      ! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
               
   ! COMPOSANTE 2            
      ! INTEGRATION
               RHS = 0.0d0
               do k = 1,MXE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + MXE%CurlHk(2,k)*Psi(1:4,k)*MXE%Weight3D(k)
               enddo
            
      ! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
      ! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
               
   ! COMPOSANTE 3            
      ! INTEGRATION
               RHS = 0.0d0
               do k = 1,MXE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + MXE%CurlHk(3,k)*Psi(1:4,k)*MXE%Weight3D(k)
               enddo
            
      ! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
      ! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo                          
            endif                    


! LA DENSITE DE FLUX MAGNETIQUE
            if( MXE%OptVar(2) )then
               call MXFluxDensity( MXE%PD, material, e, MXE%nbQuad3D,
     &            MXE%Hk, MXE%Bk, err )

         ! AJOUT DE LA PARTIE IRREVERSIBLE
               call MXIrreversibility( MXE%PD, material, e, 
     &            MXE%nbQuad3D, MXE%Hk, MXE%Yk, MXE%dYk, .false., err )

                  MXE%Bk = MXE%Bk + MXE%Yk

! COMPOSANTE 1            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MXE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + MXE%Bk(1,k)*Psi(1:4,k)*MXE%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
               
! COMPOSANTE 2            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MXE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + MXE%Bk(2,k)*Psi(1:4,k)*MXE%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
               
! COMPOSANTE 3            
! INTEGRATION
               RHS = 0.0d0
              do k = 1,MXE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + MXE%Bk(3,k)*Psi(1:4,k)*MXE%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo                          
            endif    
            
! MATERIAUX            
            if(MXE%OptVar(3))then 
! ECRITURE            
               write(IOS_SOL, '(E23.16)') 1.0d0*material
               write(IOS_SOL, '(E23.16)') 1.0d0*material
               write(IOS_SOL, '(E23.16)') 1.0d0*material
               write(IOS_SOL, '(E23.16)') 1.0d0*material
            endif

! CALCUL DES PERTES
            if(MXE%OptVar(4))then

   ! PERTES JOULE
               call MXResistivity( MXE%PD, material,0, MXE%nbQuad3D,
     &            MXE%HVI, MXE%Hk, MXE%CurlHk, MXE%rhok, MXE%drhok,
     &            .false., err )

      ! INTEGRATION SUR L'ELEMENT
               do k = 1, MXE%nbQuad3D
                  do i = 1, 3
                  do j = 1, 3
                     MXE%JouleLoss(material) = MXE%JouleLoss(material) +
     &                  MXE%rhok(i,j,k)*MXE%CurlHk(i,k)*MXE%CurlHk(j,k)*
     &                  MXE%weight3D(k)*MXE%absJac3D
                  enddo
                  enddo
               enddo

   ! PERTES HYSTERESIS
               if( MXE%unsteady )then
                  call MXPermeability( MXE%PD, material, e, 
     &               MXE%nbQuad3D, MXE%Hk, MXE%muk, MXE%dmuk, .false.,
     &               err )

         ! PARTIE IRREVERSIBLE (ON APPELLE PAS EN DOUBLE)
                  if( .not. MXE%OptVar(2) )then
                     call MXIrreversibility( MXE%PD, material, e, 
     &                  MXE%nbQuad3D, MXE%Hk, MXE%Yk, MXE%dYk, .false., 
     &                  err )
                  endif

         ! DERIVEE DE B
                  call MXETimeDiffBk( MXE, e, SOLCj, MXE%dHkdt, MXE%muk, 
     &               MXE%Yk, MXE%dBkdt, err )

         ! INTEGRATION SUR L'ELEMENT
                  do k = 1, MXE%nbQuad3D
                     do i = 1, 3
                        MXE%HystLoss(material) = MXE%HystLoss(material)
     &                     + MXE%Hk(i,k)*MXE%dBkdt(i,k)*MXE%weight3D(k)
     &                        *MXE%absJac3D
                     enddo
                  enddo
               endif

            endif


         enddo

! ECRITURE DES PERTES
         if(MXE%OptVar(4))then
            open( unit=IOS_LOSS, file='DarylLosses.txt', status='old',
     &         position='append' )
            
            write(IOS_LOSS,'(E24.16)',advance='no') time
            do material = 1, nbMaterial
               if( MXE%activeMat(material) )then
   ! CALCUL DES PERTES TOTALE
                  MXE%ACLOSS = MXE%ACLOSS + MXE%JouleLoss(material)
   ! ECRITURE
                  write(IOS_LOSS,'(E24.16)',advance='no')
     &               MXE%JouleLoss(material)
                  write(IOS_LOSS,'(E24.16)',advance='no')
     &               MXE%HystLoss(material)
               endif
            enddo
            write(IOS_LOSS,*) ''

            close(IOS_LOSS)
         endif

      endif

! ! DEBUG
!       open( unit=IOS_DEBUG, file='debug.txt', status='old',
!      &   position='append' )
!       write(IOS_DEBUG,'(3E23.16)') MXE%dBkdt(1,1), MXE%dBkdt(2,1),
!      &                             MXE%dBkdt(3,1)
!       close(IOS_DEBUG)

! AUTRES DONNEES NECESSAIRES AU REDEMARRAGE (NON LUES PAR LE POSTPROC)  
! RECUPERATION DES PAS DE TEMPS COURANTS   
      write(IOS_SOL, '(E23.16)')  time
      write(IOS_SOL, '(E23.16)')  dt
      write(IOS_SOL, '(E23.16)')  MXE%ACLOSS
      write(IOS_SOL, '(E23.16)')  MXE%current
      
      close(IOS_SOL)
      
      call delNI(P1DNI,err)

      err = OK()
      return 
      end subroutine MXEWriteSolution
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXEReadSolution( MXE, filename, maxTimeStep, timeStep,
     &   t, dt, SOL, RESTART, err )
! ARGUMENT(S)
      type(MXEData), intent(inout)                    :: MXE
      character(len=*), intent(in)                    :: filename
      integer, intent(in)                             :: maxTimeStep
      integer, intent(inout)                          :: timeStep
      double precision, dimension(:), intent(inout)   :: t
      double precision, intent(inout)                 :: dt
      type(DoublePointer), dimension(:), intent(inout):: SOL
      logical, intent(inout)                          :: RESTART
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: iterNb
      integer                                   :: nbUnknown
      integer                                   :: nbDOF
      integer                                   :: nbOptDOF
      integer                                   :: idum
      integer                                   :: nbz
      integer                                   :: nbOfZero
      double precision                          :: ddum
      character(len=CST_BUFFLEN)                :: filename_ext = ''
      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message

      character(len=CST_BUFFLEN)                :: cwd

! INITIALISATION
      timeStep = 0
      from     = 'MXEReadSolution'
      message  = ''
      
! CHARGEMENT DE LA SOLUTION INITIALE OU DE REDEMARRAGE
      open(unit=IOS_SOL, file=trim(filename), action='read')
      read(IOS_SOL,*) iterNb

! VERIFICATION 
      restart = .false.
      if(iterNb < 0) then
         timeStep = 0
         t        = 0.0d0
         close(IOS_SOL)
         err = OK()
         return
      endif
      
      read(IOS_SOL,*) nbDOF
      read(IOS_SOL,*) nbOptDOF
      
! VERIFICATION 
      if(nbDOF /= getMeshNbDOF(MXE%MD,err))then 
         err = FAILURE()
         call WriteErrMessage(err, from,'file nbDOF /= nbDOF')
         return
      endif
      
! LECTURE DES DONNEES     
      do i = 1, nbDOF
         read(IOS_SOL,*) SOL(1)%DP(i)
      enddo  
      
 ! FICHIER DE SOLUTION ITINIAL (ON PEUT ARRETER ICI)
      if(iterNb == 0)then
         timeStep = 0
         err = OK()
         close(IOS_SOL) 
         return
      endif
      
! LECTURE DE DONNEES OPTIONNELLES
      do i = 1,nbOptDOF
         read(IOS_SOL,*) ddum
      enddo
      
! LECTURE DES AUTRES DONNEES NECESSAIRES AU REDEMARRAGE
      read(IOS_SOL,*) t(1)
      read(IOS_SOL,*) dt

! C'EST UN FICHIER DE REDEMARRAGE      
      if(iterNb > 1 .and. MXE%unsteady)then
         timeStep = iterNb
         
! C'EST UN FICHIER DE REDEMARRAGE
         restart = .true.
         do i = 2, MAXNBSOL 
            call MXEReadRestartSOL( MXE, iterNb, maxTimeStep, t(i), 
     &         SOL(i)%DP, err ) 
         enddo
      else
         err = FAILURE()
         message = 'Un redemarrage necessite au moins 3 fichiers *.sol.'
         call WriteErrMessage(err, from, message)
      endif        
      
      err = OK()
      return
      end subroutine MXEReadSolution
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine MXEReadRestartSOL( MXE, iterNb, maxTimeStep, t, SOL,
     &   err)
      implicit none
! ARGUMENTS
      type(MXEData), intent(inout)                    :: MXE
      integer, intent(inout)                          :: iterNb
      integer, intent(in)                             :: maxTimeStep
      double precision, intent(inout)                 :: t
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: i  
      integer                                   :: idum
      double precision                          :: ddum
      integer                                   :: nbDOF
      integer                                   :: nbOptDOF
      character(len=CST_BUFFLEN)                :: filename_ext = ''
      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message

! INITIALISATION
      from     = 'NSEReadSolution'
      message  = ''      
      
! LECTURE DU PAS DE TEMPS PRECEDENT
      iterNb = iterNb-1

! IDENTIFICATION DU PROCHAIN FICHIER A CONSULTER
      filename_ext = './sol/iter_'

      filename_ext = trim(filename_ext)//
     &   trim( FILL0( iterNb, maxTimeStep ) )
         
      idum = iterNb
      if(idum < 0) idum = 0 
      filename_ext = trim(filename_ext)//trim(itoaF95(abs(idum))) 
      filename_ext = trim(filename_ext)//'.sol'
         
! CHARGEMENT DE LA SOLUTION INITIALE OU DE REDEMARRAGE
      open(unit=IOS_SOL, file=trim(filename_ext), action='read')
      read(IOS_SOL,*) iterNb
      read(IOS_SOL,*) nbDOF
      read(IOS_SOL,*) nbOptDOF
      
! VERIFICATION 
      if(nbDOF /= getMeshNbDOF(MXE%MD,err))then 
         err = FAILURE()
         call WriteErrMessage(err,from,'file nbDOF /= nbDOF')
         return
      endif  
         
! LECTURE DES DONNEES     
      do i = 1, nbDOF
         read(IOS_SOL,*) SOL(i)
      enddo    
         
! LECTURE DE DONNEES OPTIONNELLES
      do i = 1,nbOptDOF
         read(IOS_SOL,*) ddum
      enddo         
         
! LECTURE DES AUTRES DONNEES NECESSAIRES AU REDEMARRAGE
      read(IOS_SOL,*) t
      
      close(IOS_SOL) 
      end subroutine MXEReadRestartSOL
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXESolutionInitialize( MXE, maxTimeStep, iterNb, t, 
     &   dt, SOL, RESTART, err )
      implicit none     
! ARGUMENT(S)
      type(MXEData), intent(inout)                    :: MXE
      integer, intent(in)                             :: maxTimeStep
      integer, intent(inout)                          :: iterNb
      double precision, dimension(:), intent(inout)   :: t 
      double precision, intent(inout)                 :: dt
      type(DoublePointer), dimension(:), intent(inout):: SOL
      logical, intent(inout)                          :: RESTART
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                         :: i
      integer                                         :: material
      integer                                         :: nbMaterial
      integer                                         :: nbDOF
      double precision                                :: ti, tf
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'MXESolutionInitialize'
       
! CHARGEMENT DE LA SOLUITON INITIALE  
      call SetInitialSolution(MXE%MD, SOL(1)%DP, err)
      if(err /= 0) then
         err = FAILURE()
         message = 'SetInitialSolution'
         call WriteErrMessage(err,from, message)
         return
      endif   

! ON VERIFIE S'IL Y EN A UNE FOURINE DANS UN FICHIER ET ON ECRASE
      call MXEReadSolution(MXE, 'Daryl.sol', maxTimeStep, iterNb, t,
     &   dt, SOL, RESTART, err )     
      if(err /= 0) then
         err = FAILURE()
         message = 'MXEReadSolution'
         call WriteErrMessage(err,from, message)
         return
      endif

! ON VA CHERCHER L'HISTORIQUE SI NECESSAIRE
      if( RESTART .and. useHistory(MXE%HD) )then
          call MXEReadHistory( MXE, iterNb, err )
      endif
      if(err /= 0) then
         err = FAILURE()
         message = 'MXEReadHistory'
         call WriteErrMessage(err,from, message)
         return
      endif


! NOUVELLE SIMULATION
      if(.not. RESTART)then

!    ! DEBUG
!          open( unit=IOS_DEBUG, file='debug.txt', status='replace' )
!          write(IOS_DEBUG,'(a16)') 'Test'
!          close(IOS_DEBUG)

! ECRITURE DE L'EN-TETE DU FICHIER DE PERTES
      if(MXE%OptVar(4))then 
         nbMaterial = getMeshNbElTag( MXE%MD, err )
         open( unit=IOS_LOSS, file='DarylLosses.txt', status='replace' )

         write(IOS_LOSS,'(a24)',advance='no') ' Time..................|'
         do material = 1, nbMaterial
            if( MXE%activeMat(material) )then
               write(IOS_LOSS,'(a24)',advance='no')
     &            ' '//trim(FILL0(material,9999))//
     &            trim(itoaF95(material))//':Joule............|'
               write(IOS_LOSS,'(a24)',advance='no')
     &            ' '//trim(FILL0(material,9999))//
     &            trim(itoaF95(material))//':Hysteresis.......|'
            endif
         enddo
         write(IOS_LOSS,*) ''
         
         close(IOS_LOSS)
      endif

! IMPOSITION DES CONDITIONS FRONTIERES
         t(1)  = 0.0d0
         call MXEBoundaryCondition(MXE, t(1), SOL(1)%DP, err)
         if(err /= 0) then
            err = FAILURE()
            message = 'SetInitialSolution'
            call WriteErrMessage(err,from, message)
            return
         endif
         
         t(1)  = -dt       
         do i = 2, MAXNBSOL
            t(i) = t(i-1) - dt
            call MXEBoundaryCondition(MXE, t(i-1), SOL(i)%DP, err)
         enddo
      endif      
           
      err = OK()
      return
      end subroutine MXESolutionInitialize
!======================================================================!
!                                                                      !
!======================================================================!            
      subroutine MXEBoundaryCondition(MXE, time, SOL, err)
      implicit none     
! ARGUMENT(S)
      type(MXEData), intent(inout)                    :: MXE
      double precision, intent(in)                    :: time
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

 ! VARIABLES
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'MXEBoundaryCondition'
      
! IMPOSITION DES CONDITION DE DIRICHLET
      call DirichletUpdate(MXE%MD, SOL, time, err)
      if(err /= 0) then 
         err = FAILURE()
         message = 'DirichletUpdate'
         call WriteErrMessage(err,from, message)
         return
      endif
      
      err = OK()
      return
      end subroutine MXEBoundaryCondition     
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine MXESolutionUpdate(MXE, SOL, err)
      implicit none     
! ARGUMENT(S)
      type(MXEData), intent(inout)                    :: MXE
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

 ! VARIABLES
      double precision                                :: ti, tf
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'MXESolutionUpdate'
      
      err = OK()
      return
      end subroutine MXESolutionUpdate
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine MXETimeStepInitialize(MXE, SOL, dSOLdt, SOLCj, err)
      implicit none 
! ARGUMENTS
      type(MXEData) , intent(inout)                   :: MXE
      type(DoublePointer), dimension(:), intent(inout):: SOL
      double precision, dimension(:), intent(inout)   :: dSOLdt
      double precision                                :: SOLCj
      integer, intent(out)                            :: err

! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message = ''     
      
! INITIALISATION
      from = 'MXETimeStepInitialize'      
      
      err = OK()
      return
      end subroutine  MXETimeStepInitialize         
!======================================================================!
!                                                                      !
!======================================================================! 
       subroutine MXETimeStepUpdate
     &   (
     &   MXE, time, SOL, dSOLdt, realloc, err
     &   )
      implicit none 
! ARGUMENTS
      type(MXEData) , intent(inout)                   :: MXE
      double precision, intent(in)                    :: time
      type(DoublePointer), dimension(:), intent(inout):: SOL
      double precision, dimension(:), intent(inout)   :: dSOLdt
      logical, intent(out)                            :: realloc
      integer, intent(out)                            :: err

! VARIABLES
      character(len=CST_BUFFLEN)                   :: from
      character(len=CST_BUFFLEN)                   :: message = ''     
      
! INITIALISATION
      from = 'MXETimeStepUpdate'   

! MISE-A-JOURS 
      realloc = .false.

! RETOUR RAPIDE
      if(time <= 0.0d0) then 
         err = OK()
         return
      endif

! MISE A JOUR  DES CONDITIONS FRONTIERES
      call MXEBoundaryCondition( MXE, time, SOL(1)%DP, err )
      if(err /= 0) then
         err = FAILURE()
         message = 'SetInitialSolution'
         call WriteErrMessage( err, from, message )
         return
      endif
                        
      err = OK()

      return
      end subroutine  MXETimeStepUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXETimeDiffBk( MXE, e, cj, dHkdt, muk, Yk, dBkdt, err )
      implicit none
! ARGUMENTS
      type(MXEData), intent(in)                       :: MXE
      integer, intent(in)                             :: e
      double precision, intent(in)                    :: cj
      double precision, dimension(:,:), intent(in)    :: dHkdt
      double precision, dimension(:,:,:), intent(in)  :: muk 
      double precision, dimension(:,:), intent(in)    :: Yk               
      double precision, dimension(:,:), intent(out)   :: dBkdt
      integer, intent(out)                            :: err

! VARIABLES
      integer                                      :: k
      integer                                      :: i

! PARTIE REVERSIBLE
      do k = 1, MXE%nbQuad3D
         do i = 1, 3
            dBkdt(i,k) = muk(i,1,k)*dHkdt(1,k)
     &                 + muk(i,2,k)*dHkdt(2,k)
     &                 + muk(i,3,k)*dHkdt(3,k)
         enddo
      enddo

! PARTIE IRREVERSIBLE
      if( useHistory(MXE%HD) )then
         do k = 1, MXE%nbQuad3D
            dBkdt(1:3,k) = dBkdt(1:3,k) + MXE%dY0dt(e,1:3,k)
     &                   + cj*( Yk(1:3,k) - MXE%Y0(e,1:3,k) )
         enddo 
      endif

      return
      end subroutine MXETimeDiffBk
!======================================================================!
!                                                                      !
!======================================================================! 
       subroutine MXETimeSchemePredictY( MXE, H0, Hp0, err )
      implicit none 
! ARGUMENTS
      type(MXEData) , intent(inout)                   :: MXE
      double precision, dimension(:), intent(in)      :: H0
      double precision, dimension(:), intent(in)      :: Hp0
      integer, intent(out)                            :: err

! VARIABLES
      integer                                      :: e, i, j, k
      integer                                      :: nbElement
      integer                                      :: material
      double precision                             :: jac
      double precision, dimension(3,3)             :: dmuHk
      character(len=CST_BUFFLEN)                   :: from
      character(len=CST_BUFFLEN)                   :: message = ''     
      
! INITIALISATION
      from = 'MXETimeSchemePredictY'

! VERIFICATION
      if( .not. useHistory(MXE%HD) )then
         err = OK()
         return
      endif

      nbElement  = getMeshNbElement( MXE%MD, err )

! MISE A JOUR DE LA DERIVEE TEMPORELLE DE LA PARTIE IRREVERSIBLE DE
! L'INDUCTION A L'ITERATION 0
      if( MXE%adapt )then

         do e = 1, nbElement

      ! RECUPERATION DES INFORMATIONS LOCALES
            material = getMeshElTag( MXE%MD, e, err )
            call getElLocalInfo( MXE, e, jac, err )

            if( getVarDOF(MXE%ED, 'H', err) > 0)then
         ! L'ORIENTATION DES ARRETES
               MXE%elEdgeSign(1:MXE%elNbEdge) = 
     &            EdgeVectSign( MXE%ED, MXE%elVertInd )

         ! LES COEFFICIENTS 
               call getElVarCoef( MXE%ED, 'H', MXE%elNumbr, H0,
     &            MXE%H, err )

               call getElVarCoef( MXE%ED, 'H', MXE%elNumbr, Hp0, 
     &            MXE%dHdt, err )


         ! TRANSFORMATION DES INTERPOLANTS
               call evalBkVI( MXE%HVI, MXE%BkMat, MXE%elEdgeSign, err )

         ! INTERPOLATION DE H EN TOUT POINT DE Quad
               call InterpBkVI( MXE%HVI, MXE%H, MXE%Hk, err )

         ! INTERPOLATION DE LA DERIVEE 
               call InterpBkVI( MXE%HVI, MXE%dHdt, MXE%dHkdt, err )

            endif

      ! CALCUL DE L'IRREVERSIBILITE 
            call MXIrreversibility( MXE%PD, material, e, MXE%nbQuad3D,
     &         MXE%Hk, MXE%Y0(e,1:3,1:MXE%nbQuad3D), MXE%dYk, .true.,
     &         err )

      ! CALCUL DE LA DERIVEE TEMPORELLE INITIALE
            do k = 1, MXE%nbQuad3D
               do i = 1, 3
                  MXE%dY0dt(e,i,k) = MXE%dYk(i,1,k)*MXE%dHkdt(1,k)
     &                             + MXE%dYk(i,2,k)*MXE%dHkdt(2,k)
     &                             + MXE%dYk(i,3,k)*MXE%dHkdt(3,k)
               enddo
            enddo

         enddo

! SI LE SCHEMA N'EST PAS ADAPTATIF
      else

         do e = 1, nbElement

      ! RECUPERATION DES INFORMATIONS LOCALES
            material = getMeshElTag( MXE%MD, e, err )
            call getElLocalInfo( MXE, e, jac, err )

            if( getVarDOF(MXE%ED, 'H', err) > 0)then
         ! L'ORIENTATION DES ARRETES
               MXE%elEdgeSign(1:MXE%elNbEdge) = 
     &            EdgeVectSign( MXE%ED, MXE%elVertInd )

         ! LES COEFFICIENTS 
               call getElVarCoef( MXE%ED, 'H', MXE%elNumbr, -Hp0,
     &            MXE%H, err )

         ! TRANSFORMATION DES INTERPOLANTS
               call evalBkVI( MXE%HVI, MXE%BkMat, MXE%elEdgeSign, err )

         ! INTERPOLATION DE -H EN TOUT POINT DE Quad
               call InterpBkVI( MXE%HVI, MXE%H, MXE%Hk, err )

            endif

      ! CALCUL DE L'IRREVERSIBILITE 
            call MXIrreversibility( MXE%PD, material, e, MXE%nbQuad3D,
     &         MXE%Hk, MXE%Y0(e,1:3,1:MXE%nbQuad3D), MXE%dYk, .false.,
     &         err )

         enddo

   ! LE TERME DE DERIVEE TEMPORELLE INITIAL
         MXE%dY0dt = 0.0d0

      endif
                        
      err = OK()

      return
      end subroutine MXETimeSchemePredictY
!======================================================================!
! MISE A JOUR DE LA STRUCTURE D'HISTORIQUE                             !
!======================================================================!
      subroutine MXEHistoryUpdate( MXE, SOL, err )
      implicit none
! ARGUMENTS
      type(MXEData), intent(inout)                    :: MXE
      double precision, dimension(:), intent(in)      :: SOL
      integer, intent(out)                            :: err

! VARIABLE(S) 
      integer                                         :: e, k
      integer                                         :: material
      integer                                         :: nbElement
      double precision                                :: jac

! MISE A JOUR DE L'HISTORIQUE
      write(IOS_STDOUT,'(a)') 'Mise a jour de l''historique'


! RECUPERATION DE DONNEES         
      nbElement  = getMeshNbElement( MXE%MD, err )

! BOUCLE SUR LES ELEMENTS
      do e = 1, nbElement

   ! RECUPERATION DU MATERIAUX AVEC HISTORIQUE
         material = getMeshElTag( MXE%MD, e, err )
         if( isRecording(MXE%HD,material) )then

      ! RECUPERATION DES INFORMATIONS LOCALES
            call getElLocalInfo( MXE, e, jac, err )
         
            if( getVarDOF(MXE%ED, 'H', err) > 0)then
      ! L'ORIENTATION DES ARRETES
               MXE%elEdgeSign(1:MXE%elNbEdge) = 
     &            EdgeVectSign( MXE%ED, MXE%elVertInd )

      ! LES COEFFICIENTS 
               call getElVarCoef( MXE%ED, 'H', MXE%elNumbr, SOL,
     &                  MXE%H, err)

      ! TRANSFORMATION DES INTERPOLANTS
               call evalBkVI( MXE%HVI, MXE%BkMat, MXE%elEdgeSign, err )

      ! INTERPOLATION DE H EN TOUT POINT DE Quad
               call InterpBkVI( MXE%HVI, MXE%H, MXE%Hk, err )

            endif

!   MISE A JOUR DE L'HISTORIQUE LOCAL
            call UpdateElHist( MXE%HD, MXE%Hk, material, e, err)

         endif

      enddo      

      return
      end subroutine MXEHistoryUpdate
!======================================================================!
! ECRITURE DE L'HISTORIQUE DE L'HISTORIQUE                             !
!======================================================================!
      subroutine MXEWriteHistory( MXE, iterNb, err )
      implicit none
! ARGUMENTS
      type(MXEData), intent(inout)                    :: MXE
      integer, intent(in)                             :: iterNb
      integer, intent(out)                            :: err

! VARIABLE(S) 
      integer                                         :: e, k
      integer                                         :: material
      integer                                         :: nbElement

! VERIFICATION D'UNE SOLUTION VALIDE
      if( iterNb < 0 )then
         err = OK()
         return
      endif

! RECUPERATION DES DONNEES
      nbElement  = getMeshNbElement( MXE%MD, err )

! ECRITURE DE L'HISTORIQUE
      write(IOS_STDOUT,'(a)') 'Ecriture de l''historique'

! ON REMPLACE LE FICHIER D'HISTORIQUE PRECEDENT
      open( unit=IOS_HIST, file='Daryl.hist', status='replace' )
      write(IOS_HIST, '(i0)') iterNb

      do e = 1, nbElement
         material = getMeshElTag( MXE%MD, e, err )
         if( isRecording(MXE%HD,material) )then
            write(IOS_HIST,*)
            call WriteElHist( MXE%HD, material, e, err )
         endif
      enddo

! FERMETURE DU FICHIER
      close(IOS_HIST)

      return
      end subroutine MXEWriteHistory
!======================================================================!
! LECTURE DU FICHIER D'HISTORIQUE ENREGISTRE                           !
!======================================================================!
      subroutine MXEReadHistory( MXE, iterNb, err )
      implicit none
! ARGUMENTS
      type(MXEData), intent(inout)                 :: MXE
      integer, intent(in)                          :: iterNb
      integer, intent(out)                         :: err

! VARIABLE(S) 
      integer                                      :: e, k
      integer                                      :: material
      integer                                      :: nbElement
      integer                                      :: iterNb_check
      character(len=CST_BUFFLEN)                   :: from
      character(len=CST_BUFFLEN)                   :: message = ''   

! INITIALISATION
      from = 'MXEReadHistory'

! RECUPERATION DES DONNEES
      nbElement  = getMeshNbElement( MXE%MD, err )

! ECRITURE DE L'HISTORIQUE
      write(IOS_STDOUT,'(a)') 'Lecture de l''historique'

! OUVERTURE DU FICHIER
      open( unit=IOS_HIST, file='Daryl.hist', status='old',
     &      action='read')

! VERIFICATION
      read(IOS_HIST,*) iterNb_check
      if( iterNb /= iterNb_check )then
         err = FAILURE()
         message = 'Le fichier d''historique Daryl.hist ne correspond&
     & pas a la solution de depart'
         call WriteErrMessage( err, from, message )
         return
      endif   

! LECTURE DE L'HISTORIQUE
      do e = 1, nbElement
         material = getMeshElTag(MXE%MD, e, err)
         if( isRecording(MXE%HD,material) )then
            read(IOS_HIST,*)
            call ReadElHist( MXE%HD, material, e, err )
         endif
      enddo

! FERMETURE DU FICHIER
      close(IOS_HIST)

      return
      end subroutine MXEReadHistory
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getElLocalInfo( MXE, e, jac, err )
      implicit none
! ARGUMENTS
      type(MXEData), intent(inout)                 :: MXE
      integer, intent(in)                          :: e
      double precision, intent(out)                :: jac
      integer, intent(out)                         :: err

! ON VA CHERCHER LA NUMEROTATION LOCALE
      call getMeshElNumbr( MXE%MD, e, MXE%elNumbr, err )
      call getMeshElVertex( MXE%MD, e, MXE%elVert, err )
      call getMeshElPeriodicVertInd( MXE%MD, e, MXE%elVertInd, err )

! LA MATRICE DE TRANSFORMATION DES DERIVEES
      call getBkMat( MXE%elVert, MXE%BkMat, jac, err )
      
      return
      end subroutine getElLocalInfo
!======================================================================!
!                                                                      !
!======================================================================!
      function FILL0( nb, maxNb )
      implicit none
! ARGUMENTS
      integer                                      :: nb, maxNb
! SORTIE
      character(len=CST_BUFFLEN)                   :: FILL0

! VARIABLES
      integer                                      :: nbOfZero, nbz, i

! INITIALISATION
      FILL0 = ''

      nbOfZero = FLOOR(LOG10(1.0d0*maxNb))
      if( nb == 0)then
         nbz = 0
      else
         nbz = FLOOR(LOG10(1.0d0*abs(nb)))
      endif

      if(nbOfZero /= 0 .and.  nbz < nbOfZero)then
         do i = 1, nbOfZero - nbz
            FILL0 = trim(FILL0)//'0'
         enddo
      endif

      return
      end function
!======================================================================!
!                                                                      !
!======================================================================!

! ! DEBUG
!       open( unit=IOS_DEBUG, file='debug.txt', status='old',
!      &   position='append' )
!       write(IOS_DEBUG,'(3E23.16)') ''
!       close(IOS_DEBUG)

      end module MX3DEquationsMod