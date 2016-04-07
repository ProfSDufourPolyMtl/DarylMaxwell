      module MeshMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use IOStreamMod
      use ConstantMod
      use ErrorMod
      use BlasAddonsMod
      use EdgeGraphMod
      use ElementMod
      use QuadratureMod
      use FaceGraphMod
      use TransformMod
      use UserDefineMod
      use NodalInterpolationMod
      use VectorialInterpolationMod
      use ServiceFunctionMod

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!


!======================================================================!
! CONSTANTES PROPRE AU MODULE                                          !
!======================================================================!
      integer, parameter, private               :: MAXTAG       = 16
      integer, parameter, private               :: MAXCURRENT   = 16
      integer, parameter, private               :: MAXOPTIONAL  = 64

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type, private :: MeshVar
      character(len=8)                          :: name        = ''
      integer                                   :: nbDOF       = 0
      integer, dimension(:), pointer            :: numbr       => NULL()
      integer, dimension(:), pointer            :: Offset      => NULL()
      integer                                   :: nbUnknown   = 0
      integer                                   :: nbKnown     = 0
      logical                                   :: disc        = .false.
      logical                                   :: vect        = .false.
      end type MeshVar           
!======================================================================!
!                                                                      !
!======================================================================!
      type, private :: FluxTable
! A LA BASE, ON CONSTRUIT TOUJOURS P1
      logical                                   :: isP1       = .true.
      logical                                   :: isP2       = .false.
      integer, dimension(:,:),pointer           :: faceNumP1  => NULL()
      integer, dimension(:,:),pointer           :: ElNumP1    => NULL()
      integer, dimension(:,:),pointer           :: faceNumP2  => NULL()
      integer, dimension(:,:),pointer           :: ElNumP2    => NULL()
      end type FluxTable
!======================================================================!
!                                                                      !
!======================================================================!
      type :: MeshData
      private
! ELEMENT DE REFERENCE
      type(ElementData), pointer                :: ED           =>NULL()
      
! QUADRATURE
      type(QuadratureData), pointer             :: QD           =>NULL()    

! TABLE DE FLUX
      type(FluxTable)                           :: FT            

! TABLE DES TAGS POUR LES FACES
      integer, dimension(:,:), pointer          :: TagFace      =>NULL()
! LA RENUMEROTATION
      integer, dimension(:), pointer            :: renum
      logical                                   :: isRenum      =.false.

! LES NOEUDS
      integer                                   :: nbNode       = 0
      integer                                   :: nbGeoNode    = 0
      integer                                   :: nbEdgeNode   = 0
      integer                                   :: nbFaceNode   = 0
      integer                                   :: nbIntNode    = 0      
      integer                                   :: nbVect       = 0
      integer                                   :: nbEdgeVect   = 0
      integer                                   :: nbFaceVect   = 0
      integer                                   :: nbGeoDNode   = 0
      integer                                   :: nbEdgeDNode  = 0
      integer                                   :: nbFaceDNode  = 0
      integer                                   :: nbIntDNode   = 0

      double precision, dimension(:,:), pointer :: coord        =>NULL()
      
      integer, dimension(:,:), pointer          :: nodeTag      =>NULL()
      integer, dimension(:,:), pointer          :: edgeTag      =>NULL()
      integer, dimension(:,:), pointer          :: faceTag      =>NULL()
      integer,dimension(:), pointer             :: nbNodeTag    =>NULL()
      integer, dimension(:), pointer            :: nbEdgeTag    =>NULL()
      integer, dimension(:), pointer            :: nbFaceTag    =>NULL()

! LES ELEMENT
      integer                                   :: nbElement    = 0
      integer, dimension(:,:), pointer          :: connect      =>NULL()
      logical, dimension(:), pointer            :: elChecked    =>NULL()
      integer, dimension(:), pointer            :: ElTag     =>NULL()     
      integer                                   :: NbElTag   = 0 

! LES ELEMENTS DE SURFACES
      integer                                   :: nbSurfEL     = 0
      integer, dimension(:,:), pointer          :: SurfElTag    =>NULL()

! LES DEGRES DE LIBERTE
      type(MeshVar), dimension(MAXELVAR)        :: Var     
      integer                                   :: nbVar
      character(len=4), dimension(MAXELVAR)     :: VarName
      
! POUR LES ELEMENTS D'ARRETE (NEDELEC)
      integer                                   :: nbEdge
      integer, dimension(:,:), pointer          :: EdgeVert     =>NULL()
      
! POUR LES ELEMENTS DE FACE  (RAVIART-THOMAS)  
      integer                                   :: nbFace
      integer, dimension(:,:), pointer          :: FaceVert     =>NULL()

! MULTIPLICATEURS DE LAGRANGE POUR L'IMPOSITION D'UN COURRANT
      integer                                   :: INbDOF      = 0
      integer, dimension(:), pointer            :: INumbr      =>NULL()
      integer                                   :: INbData     = 0
      logical                                   :: isCurrent   =.false.
      integer, dimension(:), pointer            :: IData       =>NULL()
      integer, dimension(:), pointer            :: IFlag       =>NULL()
      integer                                   :: INbUnknown  = 0

! NOMBRE DE DEGRES DE LIBERTE
      integer                                   :: nbDOF        = 0

! LE GRAPHE DU MAILLAGE
      type(EdgeGraph), pointer                  :: EdgeGraph

! LE GRAPHE D'ADJACENCE
      type(FaceGraph), pointer                  :: FaceGraph

! TABLEAU NOEUD-ELEMENT
      integer, dimension(:), pointer            :: nodePtr      =>NULL()
      integer, dimension(:), pointer            :: elementList  =>NULL()

! TABLEAU DES VOISINS
      integer, dimension(:,:,:), pointer        :: neighbor     =>NULL()

! LES INCONNUS
      integer                                   :: nbUnknown    = 0
      
! TRANSFORMATION TOPOLOGIQUE POUR LES CONDITIONS PERIODIQUES
      logical                                   :: isPeriodic   =.false.
      integer, dimension(:), pointer            :: MergedNode   =>NULL()
      integer, dimension(:), pointer            :: MergedVect   =>NULL()
      

! VARIABLES OPTIONELLES DU SYSTEME
      character(len=32), dimension(MAXOPTIONAL) :: OptName        = ''
      integer                                   :: nbOptDOF       = 0
      integer                                   :: nbOpt          = 0 

! GESTION DE L'INITIALISATION
      logical                                   :: INITIALIZED  =.false.
      end type MeshData
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                             :: ReadDim
      private                             :: ReadConnect
      private                             :: ReadNode

      private                             :: addTag
      private                             :: tagAll

      private                             :: AllocNumbrTbl
      private                             :: BuildNumbr
      private                             :: BuildEdgeGraph
      private                             :: BuildFaceGraph

      private                             :: getNodeFlag
      private                             :: getNodeSOL
      private                             :: getNbGeoNodeFromFile
      
      private                             :: getVectFlag
      private                             :: getVectSOL      


      private                             :: BuildSurfaceElement

      private                             :: SomeSetup

      private                             :: ConnectAnalyse
      private                             :: ConnectRenum

      private                             :: JacobianVerify

      private                             :: qsortTbl1_Tbl2

      private                             :: AllocFluxTbl
      private                             :: FluxExtNode

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MeshVarInitialize(MD, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      integer, intent(out)                         :: err
      
! VARIABLES
      integer                                      :: i 
      integer                                      :: ID

! MISE A ZERO DE TOUTES LES VARIABLES
      do i = 1, MAXELVAR
         MD%Var(i)%name       = ''
         MD%Var(i)%nbDOF      = 0
         MD%Var(i)%numbr      => NULL()
         MD%Var(i)%Offset     => NULL()
         MD%Var(i)%nbUnknown  = 0
         MD%Var(i)%nbKnown    = 0
         MD%Var(i)%disc       = .false.
         MD%Var(i)%vect       = .false.
      enddo      
      
! ACQUISIITON DES VARIABLES ACTIVES 
      call GetActiveVar(MD%ED,MD%VarName,MD%nbVar,err)
      
! INITIALISATION DES VARIABLES ACTIVES
      do i = 1, MD%nbVar
         ID = getVarID(trim(MD%VarName(i)),err)
         
         MD%Var(ID)%name = trim(MD%VarName(i))
         MD%Var(ID)%vect = isVectorialVar(MD%ED,trim(MD%VarName(i)),err)
         MD%Var(ID)%disc = isDiscVar(MD%ED,trim(MD%VarName(i)),err)

      enddo
      
      err = OK()
      return 
      end subroutine MeshVarInitialize
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine MeshVarFinalize(MD, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      integer, intent(out)                         :: err
      
! VARIABLES
      integer                                      :: i 
      integer                                      :: ID
      
! INITIALISATION DES VARIABLES ACTIVES
      do i = 1, MD%nbVar
         ID = getVarID(trim(MD%VarName(i)),err)
         
         MD%Var(ID)%name       = ''
         MD%Var(ID)%nbDOF      = 0
         deallocate(MD%Var(ID)%numbr)
         deallocate(MD%Var(ID)%Offset)
         nullify(MD%Var(ID)%numbr)
         nullify(MD%Var(ID)%Offset)        
         MD%Var(ID)%nbUnknown  = 0
         MD%Var(ID)%nbKnown    = 0
         MD%Var(ID)%disc = .false.         
         MD%Var(ID)%vect = .false.
      enddo
      
      err = OK()
      return 
      end subroutine MeshVarFinalize    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MeshInitialize(MD, ED, QD, isDG, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      type(ElementData), intent(inout), pointer    :: ED
      type(QuadratureData), intent(inout), pointer :: QD
      logical, intent(in)                          :: isDG
      integer, intent(out)                         :: err

! VARIABLE(S)
      integer                                   :: i          = 0
      integer                                   :: elNbNode   = 0
      integer                                   :: elNbFace   = 0
      character(len=8)                          :: elType     = ''
      logical                                   :: message
      
      character(len=CST_BUFFLEN)                :: from
      
      character(len=16)                :: filename
      integer                          :: a

! INITIALISATION
      from = 'MeshInitialize'
      
! VERIFICATION
      if(.not. isElementInitialized(ED))then
         err = FAILURE()
         call WriteErrMessage(err, 'meshInitialize1')
         return 
      endif

      if(MD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'meshInitialize2')
         return 
      endif
      
! CONNECTION A L'ELEMENT DE REFERENCE
      if(associated(ED))then 
         if(isElementInitialized(ED))then 
            MD%ED => ED
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Element non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Element => NULL()')
      endif  
      
! INITIALISATION DES VARIABLES
      call MeshVarInitialize(MD, err)
            
! CONNECTION A LA QUADRATURE
      if(associated(QD))then 
         if(isQuadratureInitialized(QD))then 
            MD%QD => QD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Element non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Element => NULL()')
      endif          

! JE LE MET EN PREMIER, CAR ON DOIT APPELER DES FONCTION
      MD%INITIALIZED =.true.

! GESTION DE L'IMPRESSION DES MESSAGES D'ETATS
      message = .false. 

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE ELEMENT
      elNbNode = getVarElNbNode(MD%ED, '',err)
      elNbFace = getElNbFace(MD%ED, err)
      elType   = getElType(MD%ED, err)

! ATTENTION : DANS CE QUI SUIS, L'ORDRE D'APPEL DES FONCTIONS
! EST TRES IMPORTANT.  CHAQUE FONCTION PREPARE LES VARIABLES 
! NECESSAIRE A AL SUIVANTE.

! CHARGEMENT ET COMPLETION DES DONNEES DU MAILLAGE *.MESH
      open(unit=IOS_MESH, file=IOS_MESHFILE, action='read')
! VERIFICATION DE LA DIMENSION
      if(ReadDim(err) /= 3)then
         close(IOS_MESH)
         err = DIMENSION_ERR()
         call WriteErrMessage(err, 'meshInitialize3')
         return
      endif

! CHARGEMENT DE LA TABLE DE CONNECTIVITE GEOMETRIQUE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Chargement de la connectivite geometrique         |"
      call ReadConnect(MD, err)
      if(err /= OK()) return

! ANALYSE DU MAILLAGE (CONSTRUCTION D'UNE TABLE DE RENUMEROTATION)
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Analyse de la connectivite geometrique            |"
      call ConnectAnalyse(MD, err)
      if(err /= OK()) return

! RENUMEROTATION DES NOEUD SI NECESSAIRE
      if(MD%isRenum)then
         if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Renumerotation de la connectivite geometrique     |"
      endif
      call ConnectRenum(MD, err)
      if(err /= OK()) return

! CONSTRUCTION DES GRAPHES DU MAILLAGE
      allocate(MD%EdgeGraph, stat=err)
      if(err==0) allocate(MD%FaceGraph, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'CFDInitialize')
         return
      endif

      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction du graphe des arretes                |"
      call BuildEdgeGraph(MD, err)
      if(err /= 0) return

      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction du graphe des faces                  |"
      call BuildFaceGraph(MD, err)
      if(err /= OK()) return

! CONSTRUCTION DE LA LISTE DES ELEMENTS PARTAGEANT UN NOEUD DONNE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction de la table noeud-elements           |"
      call BuildNodeElement(MD, err)
      if(err /= OK()) return

! ALLOCATION DE LA LISTE DES VOISINS 
      allocate(MD%neighbor(MD%nbElement, elNbFace, 2), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'meshInitialize')
      endif

! CONSTRUCTION DE LA LISTE DES VOISINS 
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction de la table des elements voisins     |"
      call BuildNeighbor(MD%FaceGraph, MD%neighbor, err)
      if(err /= OK()) return

! ATTRIBUTION DU NOMBRE DE NOEUDS UTILISES PAR VARIABLE 
! ICI, ON DEFINIT :
!      LE NOMBRE DE NOEUDS SUR LES ARRETES
!      LE NOMBRE DE NOEUDS SUR LES FACES
!      LE NOMBRE DE NOEUDS INTERIEURS
!      LE NOMBRE DE NOEUDS TOTAL
!      LE NOMBRE DE NOEUDS UTILISES PAR CHAQUE VARIABLE
      call SomeSetup(MD, err)
      if(err /= OK()) return
      
! CHARGEMENT DE LA TABLE DES COORDONNEES GEOMETRIQUES
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Chargement des coordonnees geometriques           |"
      call ReadNode(MD, err)
      if(err /= OK()) return

! ON S'ARRANGE POUR QUE TOUS LES JACOBIENS SOIENT POSITIFS
! CALCUL DES JACOBIENS ET COMMUTATION DE 2 NOEUDS SI NECESSAIRE
! POUR EN ASSURER LA POSITIVITE.  IL EST IMPORTANT DE FAIRE 
! CETTE OPERATION AVANT LA COMPLETION DE LA TABLE DE CONNECTIVITE ET 
! DE LA TABLE DE CORRDONNEES.  SINON, ON VA SE RETROUVER AVEC DES 
! NOEUDS MAL NUMEROTES SUR LES ARRETES.
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Verification de la non-nullite des jacobiens      |"
      call JacobianVerify(MD, err)
      if(err /= OK()) return

      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction de la table des elements de surface  |"
      call BuildSurfaceElement(MD,err)

! COMPLETION DE LA TABLE DE CONNECTIVITE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Completion de la table de connectivite            |"
      call FillConnect(MD, err)
      if(err /= OK()) return

! COMPLETION DE LA TABLE DES COORDONNEES
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Completion de la table des coordonnees            |"
      call FillCoord(MD, err)
      if(err /= OK()) return

! TAGAGE DES NOEUDS DE SURFACE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Attribution des codes noeuds                      |"
      call tagAll(MD, err)
      if(err /= OK()) return

! INITIALISATION DES CONDITIONS PERIODIQUES
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Initialisation des conditions periodiques         |"
      call PeriodicInitialize(MD, err)
! 
! INITIALISATION DES CONDITIONS DE FluxS
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Initialisation des conditions de courrants        |"
      call CurrentInitialize(MD, err)

! CONSTRUCTION DES TABLES NUMER
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction des tables de numerotation           |"
      call AllocNumbrTbl(MD, err)
      call buildNumbr(MD, err)
      if(err /= OK()) return

! CONSTRUCTION DES TABLES NUMER POUR LES FLUX
      if(isDG)then
         if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction des tables de numerotation des flux  |"
         call AllocFluxTbl(MD, ED, err)
         call FluxExtNode(MD, ED, err)
         if(err /= OK()) return
      endif

! DESTRUCTION DES GRAPHES, LEUR TRAVAIL EST TERMINE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Destruction des graphes                           |"

      call delEdgeGraph(MD%EdgeGraph, err)
      if(err /= OK()) return 

      call delFaceGraph(MD%FaceGraph, err)
      if(err /= OK()) return

! FIN DU CHARGEMENT ET COMPLETION DES DONNEES DU MAILLAGE (REVOIR CA)
      close(IOS_MESH)
      
      MD%OptName        = ''
      MD%nbOptDOF       = 0
      MD%nbOpt          = 0

      err = OK()
      return
      end subroutine MeshInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isMeshInitialized(MD)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD

      isMeshInitialized = MD%INITIALIZED
      return
      end function isMeshInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MeshFinalize(MD, err)
      implicit none ! SUR LA COMPOSANTE W
! ARGUMENT
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then 
         err = OK()
         return
      endif 

! DESALLOCATION
      if(associated(MD%SurfElTag)) then 
         deallocate(MD%SurfElTag)
         nullify(MD%SurfElTag)
      endif 

      if(associated(MD%connect)) then 
         deallocate(MD%connect)
         nullify(MD%connect)
      endif 

      if(associated(MD%elChecked)) then 
         deallocate(MD%elChecked)
         nullify(MD%elChecked)
      endif
      
      if(associated(MD%ElTag)) then 
         deallocate(MD%ElTag)
         nullify(MD%ElTag)
      endif
 
      if(associated(MD%coord)) then 
         deallocate(MD%coord)
         nullify(MD%coord)
      endif 
      
      if(associated(MD%nodeTag)) then 
         deallocate(MD%nodeTag)
         nullify(MD%nodeTag)
      endif 
 
      if(associated(MD%nbNodeTag)) then 
         deallocate(MD%nbNodeTag)
         nullify(MD%nbNodeTag)
      endif 
 
      if(associated(MD%EdgeTag)) then 
         deallocate(MD%EdgeTag)
         nullify(MD%EdgeTag)
      endif 
      
      if(associated(MD%nbEdgeTag)) then 
         deallocate(MD%nbEdgeTag)
         nullify(MD%nbEdgeTag)
      endif 
      
      if(associated(MD%FaceTag)) then 
         deallocate(MD%FaceTag)
         nullify(MD%FaceTag)
      endif 
 
      if(associated(MD%nbFaceTag)) then 
         deallocate(MD%nbFaceTag)
         nullify(MD%nbFaceTag)
      endif 

      if(associated(MD%renum)) then 
         deallocate(MD%renum)
         nullify(MD%renum)
      endif 

      call MeshVarFinalize(MD,err)

      if(associated(MD%neighbor)) then 
         deallocate(MD%neighbor)
         nullify(MD%neighbor)
      endif

      if(associated(MD%nodePtr)) then 
         deallocate(MD%nodePtr)
         nullify(MD%nodePtr)
      endif

      if(associated(MD%elementList)) then 
         deallocate(MD%elementList)
         nullify(MD%elementList)
      endif

      if(associated(MD%INumbr)) then 
         deallocate(MD%INumbr)
         nullify(MD%INumbr)
      endif
      
      if(associated(MD%IData)) then 
         deallocate(MD%IData)
         nullify(MD%IData)
      endif
      
      if(associated(MD%IFlag)) then 
         deallocate(MD%IFlag)
         nullify(MD%IFlag)
      endif
      
      if(associated(MD%EdgeVert)) then 
         deallocate(MD%EdgeVert)
         nullify(MD%EdgeVert)
      endif
      
      if(associated(MD%FaceVert)) then 
         deallocate(MD%FaceVert)
         nullify(MD%FaceVert)
      endif
      
      if(associated(MD%EdgeGraph))then 
         deallocate(MD%EdgeGraph)
         nullify(MD%EdgeGraph)
      endif
      
      if(associated(MD%FaceGraph))then 
         deallocate(MD%FaceGraph)
         nullify(MD%FaceGraph)
      endif
      
      if(associated(MD%MergedNode)) then 
         deallocate(MD%MergedNode)
         nullify(MD%MergedNode)
      endif
      
      if(associated(MD%MergedVect)) then 
         deallocate(MD%MergedVect)
         nullify(MD%MergedVect)
      endif

      if(associated(MD%FT%faceNumP1)) deallocate(MD%FT%faceNumP1)
      if(associated(MD%FT%ElNumP1)) deallocate(MD%FT%ElNumP1)
      if(associated(MD%FT%faceNumP2)) deallocate(MD%FT%faceNumP2)
      if(associated(MD%FT%ElNumP2)) deallocate(MD%FT%ElNumP2)


      if(associated(MD%TagFace)) deallocate(MD%TagFace)
      
      MD%OptName        = ''
      MD%nbOptDOF       = 0
      MD%nbOpt          = 0
      
      nullify(MD%ED)
      nullify(MD%QD)

      MD%INITIALIZED = .false.

      err = OK()
      return 
      end subroutine MeshFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshElNumbr(MD, e, elNumbr, err)
      implicit none 
! ARGUMENT(S)     
      type(MeshData), intent(in)                :: MD
      integer, intent(in)                       :: e
      integer, dimension(:), intent(inout)      :: elNumbr
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: VarNBELDOF
      integer, dimension(:), pointer            :: VarELDOFIND  =>NULL()

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: m            = 0 
      integer                                   :: n            = 0
      integer                                   :: ID           = 0

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         elNumbr = 0

         err = FAILURE()
         call WriteErrMessage(err, 'getMeshElNumbr')
         return 
      endif

! CORPS DE LA FONCTION 
      k = 0
      do n = 1, MD%nbVar
         ID         = getVarID(MD%VarName(n),err)
         VarNBELDOF = getVarNBELDOF(MD%ED,MD%VarName(n),err)    
         call getVarELDOFIND(MD%ED,MD%VarName(n), VarELDOFIND,err)
         do i = 1, VarNBELDOF
            k = k + 1
            j = VarELDOFIND(i)
            m = MD%connect(j,e) + MD%Var(ID)%Offset(i)
            elNumbr(k) = MD%Var(ID)%numbr(m)
         enddo

      enddo 
      nullify(VarELDOFIND)

      err = OK()
      return
      end subroutine getMeshElNumbr
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DirichletUpdate(MD, SOL, t, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)                   :: MD
      double precision, dimension(:), intent(inout)   :: SOL
      double precision, intent(in)                    :: t
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0 
      integer                                   :: ID
      integer                                   :: e1
      integer                                   :: e2
      double precision                          :: val          = 0.0d0
      integer                                   :: nbQuad       = 0
      double precision, dimension(:,:), pointer :: Quad        => NULL()
      double precision, dimension(:), pointer   :: Weight      => NULL()
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         SOL = 0.0d0

         err = FAILURE()
         call WriteErrMessage(err,'DirichletUpdate')
         return
      endif

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE ELEMENT
! DEGRE DE LIBERTE PAR NOEUDS PAR VARIABLE
      nbQuad = getQuadNbPoint(MD%QD,1,err)
      call getQuadPoint(MD%QD,1,Quad,err)
      call getQuadWeight(MD%QD,1,Weight,err)

! RECHERCHE DES DDL CONNUS
      do n = MD%nbVar, 1, -1
         ID = getVarID(MD%VarName(n),err)
         if(.not. MD%Var(ID)%disc)then 
            do i = 1, MD%Var(ID)%nbDOF
               if(MD%Var(ID)%numbr(i)>MD%nbUnknown)then 
                  if(MD%Var(ID)%vect) then
                     if(MD%nbEdgeTag(i)>0)then 
                        e1  = MD%EdgeVert(1,i)
                        e2  = MD%EdgeVert(2,i)
                        
                        val = getVectSOL
     &                  (
     &                  MD%Var(ID)%name, MD%EdgeTag(:,i),  
     &                  MD%nbEdgeTag(i), Quad, Weight, nbQuad,  
     &                  MD%coord(:,e1), MD%coord(:,e2), t
     &                  )
                        SOL(MD%Var(ID)%numbr(i)) = val
                     endif
                  else
                     if(MD%nbNodeTag(i)>0)then     
                     
                        val = getNodeSOL
     &                  (
     &                  MD%Var(ID)%name, MD%NodeTag(:,i),  
     &                  MD%nbNodeTag(i), MD%coord(:,i), t
     &                  )
                        SOL(MD%Var(ID)%numbr(i)) = val
                     endif
                  endif
               endif
            enddo
         endif
      enddo
 
      nullify(Quad)
      nullify(Weight)

      err = OK()
      return
      end subroutine DirichletUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SetInitialSolution(MD, SOL, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)                   :: MD
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: e1
      integer                                   :: e2
      integer                                   :: m            = 0
      integer                                   :: n 
      integer                                   :: ID
      
      integer                                   :: nbQuad       = 0
      double precision, dimension(:,:), pointer :: Quad        => NULL()
      double precision, dimension(:), pointer   :: Weight      => NULL()
      
      double precision, dimension(3)            :: vect       = 0.0d0
      double precision, dimension(3)            :: dtmp
      double precision, dimension(3)            :: coord
      double precision, dimension(3)            :: coord1
      double precision, dimension(3)            :: coord2
      double precision                          :: SolInit
      integer                                   :: offSet
      integer                                   :: elNbDNode
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         SOL = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err,'SetInitialSolution')
         return
      endif

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE ELEMENT
! DEGRE DE LIBERTE PAR NOEUDS PAR VARIABLE
      nbQuad = getQuadNbPoint(MD%QD,1,err)
      call getQuadPoint(MD%QD,1,Quad,err)
      call getQuadWeight(MD%QD,1,Weight,err)

! ATTENTION : POUR LE MOMENT, ON NE GERE PAS DEUX VARIABLES DG EN MEME 
!             TEMPS 

! RECHERCHE DES DDL CONNUS
      do n = MD%nbVar, 1, -1
         ID =  getVarID(MD%VarName(n),err)
         if(MD%Var(ID)%disc)then
            elNbDNode = getVarElNbDNode(MD%ED,trim(MD%Var(ID)%name),err)
            offSet = MD%nbNode - MD%nbElement*elNbDNode
         endif
         do i = 1, MD%Var(ID)%nbDOF
            if(MD%Var(ID)%vect) then
               if(MD%Var(ID)%numbr(i)<=MD%nbUnknown .or. 
     &            MD%nbEdgeTag(i)==0)then  
        
                  e1 = MD%EdgeVert(1,i)
                  e2 = MD%EdgeVert(2,i)
                     
                  coord1  = MD%coord(:,e1) 
                  coord2  = MD%coord(:,e2) 
                  vect    = coord2 - coord1
                     
                  SolInit = 0.0d0
                  do k = 1, nbQuad
                     coord = coord1 + Quad(1,k)*vect

                     call InitialSolution
     &               (
     &               trim(MD%Var(ID)%name),coord,dtmp
     &               )
                     SolInit = SolInit 
     &                       + (vect(1)*dtmp(1)
     &                       +  vect(2)*dtmp(2)
     &                       +  vect(3)*dtmp(3))*Weight(k)
                  enddo
                  SOL(MD%Var(ID)%numbr(i)) = SolInit
               endif
            elseif(MD%Var(ID)%disc)then

                  call InitialSolution
     &            (
     &            trim(MD%Var(ID)%name), MD%coord(:,i+offSet),SolInit
     &            )
                  SOL(MD%Var(ID)%numbr(i)) = SolInit

            else
               if(MD%Var(ID)%numbr(i)<=MD%nbUnknown .or. 
     &            MD%nbNodeTag(i)==0)then 

                  call InitialSolution
     &            (
     &            trim(MD%Var(ID)%name), MD%coord(:,i), SolInit
     &            )
                  SOL(MD%Var(ID)%numbr(i)) = SolInit
               endif
            endif
         enddo
      enddo

! GENERALEMENT CA DONNE UNE CHANCE AUX SOLVEURS ITERATIFS.
      if(MD%isCurrent) then
         do i = 1, MD%INbDOF
            SOL(MD%INumbr(i)) = 1.0d-6
         enddo
      endif 

      err = OK()
      return
      end subroutine SetInitialSolution
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshElVertex(MD, e, vertex, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, intent(in)                             :: e
      double precision, dimension(:,:), intent(inout) :: vertex
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: nbElVert
      integer                                   :: i
      integer                                   :: n

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         vertex(:,:) = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshElVertex')
         return
      endif

! INITIALISATION
      nbElVert = getElNbVert(MD%ED, err)

! PASSAGE DES COORDONNEES DES SOMMETS DE L'ELEMENT e
      do i = 1, nbElVert
         n = MD%connect(i,e)
         vertex(:,i) = MD%coord(:,n)
      enddo

      err = OK()
      return
      end subroutine getMeshElVertex
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshElEdgeNodeCoord(MD, e, elEdgeNode, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, intent(in)                             :: e
      double precision, dimension(:,:), intent(inout) :: elEdgeNode
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: nbElVert
      integer                                   :: nbElEdge
      integer                                   :: i
      integer                                   :: n

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         elEdgeNode(:,:) = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshElVertex')
         return
      endif

! INITIALISATION
      nbElVert = getElNbVert(MD%ED, err)
      nbElEdge = getElNbEdge(MD%ED, err)

! PASSAGE DES COORDONNEES DES SOMMETS DE L'ELEMENT e
      do i = 1, nbElEdge
         n = MD%connect(i+nbElVert,e)
         elEdgeNode(:,i) = MD%coord(:,n)
      enddo

      err = OK()
      return
      end subroutine getMeshElEdgeNodeCoord
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshElVertInd(MD, e, vertInd, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                :: MD
      integer, intent(in)                       :: e
      integer, dimension(:), intent(inout)      :: vertInd
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: nbElVert
      integer                                   :: i

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         vertInd(:) = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshElVertInd')
         return
      endif

! INITIALISATION
      nbElVert = getElNbVert(MD%ED, err)

! PASSAGE DES COORDONNEES DES SOMMETS DE L'ELEMENT e
      do i = 1, nbElVert
         vertInd(i) = MD%connect(i,e)
      enddo


      err = OK()
      return
      end subroutine getMeshElVertInd
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshElPeriodicVertInd(MD, e, vertInd, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                :: MD
      integer, intent(in)                       :: e
      integer, dimension(:), intent(inout)      :: vertInd
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: nbElVert
      integer                                   :: i

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         vertInd(:) = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshElVertInd')
         return
      endif

! INITIALISATION
      nbElVert = getElNbVert(MD%ED, err)

! PASSAGE DES COORDONNEES DES SOMMETS DE L'ELEMENT e
      if(MD%isPeriodic)then 
         do i = 1, nbElVert
            vertInd(i) = MD%MergedNode(MD%connect(i,e))
         enddo
      else
         do i = 1, nbElVert
            vertInd(i) = MD%connect(i,e)
         enddo
      endif

      err = OK()
      return
      end subroutine getMeshElPeriodicVertInd         
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshConnect(MD, connect, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:,:), pointer, intent(inout) :: connect
      integer, intent(out)                            :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(connect)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshConnect')
         return
      endif

! PASSAGE DE LA TABLE DE CONNECTIVITE
      connect => MD%connect

      err = OK()
      return
      end subroutine getMeshConnect
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshElTag(MD, e, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, intent(in)                             :: e
      integer, intent(out)                            :: err
      
! VERIFICATION
      if(.not. MD%INITIALIZED .or. e <1 .or. e > MD%nbElement)then
         
         getMeshElTag = 0
         err = FAILURE()
         call WriteErrMessage(err,'getMeshElTag')
         return
      endif

! PASSAGE DE LA TABLE DES ID DE MATERIAUX PAR ELEMENT
      getMeshElTag = MD%ElTag(e)

      err = OK()
      return
      end function getMeshElTag     
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbElTag(MD, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, intent(out)                            :: err
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         
         getMeshNbElTag = 0
         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbElTag')
         return
      endif

! PASSAGE DE LA TABLE DES ID DE MATERIAUX PAR ELEMENT
      getMeshNbElTag = MD%NbElTag

      err = OK()
      return
      end function getMeshNbElTag          
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshNeighbor(MD, Neighbor, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                        :: MD
      integer, dimension(:,:,:), pointer, intent(inout) :: Neighbor
      integer, intent(out)                              :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(Neighbor)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNeighbor')
         return
      endif

! PASSAGE DE LA TABLE DES VOISINS
      Neighbor => MD%Neighbor

      err = OK()
      return
      end subroutine getMeshNeighbor
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshCoord(MD, coord, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                                :: MD
      double precision, dimension(:,:), pointer, intent(inout)  :: coord
      integer, intent(out)                                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(coord)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshCoord')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      coord => MD%coord

      err = OK()
      return
      end subroutine getMeshCoord
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshDCoord(MD, coord, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                                :: MD
      double precision, dimension(:,:), pointer, intent(inout)  :: coord
      integer, intent(out)                                      :: err

! VARIABLES
      integer                                               :: elNbDNode
      integer                                               :: offSet
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(coord)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshCoord')
         return
      endif

! POUR LE MOMENT ON GERE SEULEMENT LE CAS OU UNE VARIABLE EST DG

! RECUPERATION DES DONNEES NECESSAIRES
      elNbDNode = getVarElNbDNode(MD%ED,'',err)
      offSet = MD%nbNode - MD%nbElement*elNbDNode + 1
! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS DISCONTINUS
      coord(1:3,1:MD%nbElement*elNbDNode)=MD%coord(1:3,offSet:MD%nbNode)

      err = OK()
      return
      end subroutine getMeshDCoord
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshEdgeVert(MD, EV, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:,:), pointer, intent(inout) :: EV
      integer, intent(out)                            :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(EV)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshEdgeVert')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      EV => MD%EdgeVert

      err = OK()
      return
      end subroutine getMeshEdgeVert
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshFaceVert(MD, FV, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                       :: MD
      integer, dimension(:,:), pointer, intent(inout)  :: FV
      integer, intent(out)                             :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(FV)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshFaceVert')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      FV => MD%FaceVert

      err = OK()
      return
      end subroutine getMeshFaceVert      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshVarNumbr(MD, var, varNumbr, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      character(len=*), intent(in)                    :: var
      integer, dimension(:), pointer, intent(inout)   :: varNumbr
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                         :: ID

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'getMeshVarNumbr')
         return
      endif

! PASSAGE DE LA TABLE DE NUMEROTATION DES DLL SELON LA VARIABLE
      nullify(varNumbr)
      err = OK()
      
      select case(trim(var))         
      case('I')
         varNumbr  => MD%INumbr

      case default               
         ID = getVarID(var,err)
         if(err == 0) varNumbr => MD%Var(ID)%numbr         
      end select

      return
      end subroutine getMeshVarNumbr
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshVarNbDOF(MD, var, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      character(len=*), intent(in)                    :: var
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: ID

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'getMeshVarNbDOF')
         return
      endif

! PASSAGE DE LA TABLE DE NUMEROTATION DES DLL SELON LA VARIABLE
      getMeshVarNbDOF = 0
      err = OK()
      
      select case(trim(var))
      case('')
         getMeshVarNbDOF = MD%nbDOF

      case('I')
         getMeshVarNbDOF = MD%INbDOF   

      case default
         ID = getVarID(var, err)
         if(err == 0) getMeshVarNbDOF = MD%Var(ID)%nbDOF
      end select

      return
      end function getMeshVarNbDOF
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshVarNbUnknown(MD, var, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                :: MD
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer                                   :: ID      

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshVarNbUnknown = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshVarNbUnknown')
         return
      endif

! NOMBRE D'INCONNU SELON VARIABLE
      getMeshVarNbUnknown = 0
      err = OK()
      
      select case(trim(var))
      case('')
         getMeshVarNbUnknown = MD%nbUnknown
 
      case('I')
         getMeshVarNbUnknown = MD%INbUnknown  

      case default
         ID = getVarID(var, err)
         if(err == 0) getMeshVarNbUnknown = MD%Var(ID)%nbUnknown
         
      end select

      return
      end function getMeshVarNbUnknown
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbElement(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbElement = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbElement')
         return
      endif

! PASSAGE DE LA TABLE DE CONNECTIVITE
      getMeshNbElement = MD%nbElement

      return
      end function getMeshNbElement
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbNode')
         stop
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbNode = MD%nbNode

      return
      end function getMeshNbNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbEdge(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbEdge = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbEdge')
         stop
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbEdge = MD%nbEdge

      return
      end function getMeshNbEdge
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbFace(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbFace = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbFace')
         stop
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbFace = MD%nbFace

      return
      end function getMeshNbFace
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbVect(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbVect = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMesNbVect')
         stop
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbVect = MD%nbVect

      return
      end function getMeshNbVect      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshNodeElement(MD, nodePtr, elementList, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:), pointer, intent(out)     :: nodePtr
      integer, dimension(:), pointer, intent(out)     :: elementList
      integer, intent(out)                            :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(nodePtr)
         nullify(elementList)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNodeElement')
         return
      endif

! PASSAGE DE LA TABLE DE NOEUD-ELEMENTS
      nodePtr     => MD%nodePtr
      elementList => MD%elementList

      err = OK()
      return
      end subroutine getMeshNodeElement
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbGeoNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbGeoNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbGeoNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbGeoNode = MD%nbGeoNode

      return
      end function getMeshNbGeoNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbEdgeNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbEdgeNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbEdgeNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbEdgeNode = MD%nbEdgeNode

      return
      end function getMeshNbEdgeNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbFaceNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbFaceNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbFaceNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbFaceNode = MD%nbFaceNode

      return
      end function getMeshNbFaceNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbIntNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbIntNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbIntNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbIntNode = MD%nbIntNode

      return
      end function getMeshnbIntNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbGeoDNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbGeoDNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbGeoDNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbGeoDNode = MD%nbGeoDNode

      return
      end function getMeshNbGeoDNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbEdgeDNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbEdgeDNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbEdgeDNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbEdgeDNode = MD%nbEdgeDNode

      return
      end function getMeshNbEdgeDNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbFaceDNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbFaceDNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbFaceDNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbFaceDNode = MD%nbFaceDNode

      return
      end function getMeshNbFaceDNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbIntDNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbIntDNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbIntDNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbIntDNode = MD%nbIntDNode

      return
      end function getMeshnbIntDNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbEdgeVect(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbEdgeVect = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbEdgeVect')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbEdgeVect = MD%nbEdgeVect

      return
      end function getMeshNbEdgeVect
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbFaceVect(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbFaceVect = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbFaceVect')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbFaceVect = MD%nbFaceVect

      return
      end function getMeshNbFaceVect
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbDOF(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbDOF = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbDOF')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbDOF = MD%nbDOF

      return
      end function getMeshNbDOF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshVarUnknownRange(MD, var, LBND, UBND, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                :: MD
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: LBND
      integer, intent(out)                      :: UBND
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: i 
      integer                                   :: ID

! LBND = LOWER BOUND (LBOUND EST UN MOT RESERVE PAR LE LANGAGE) 
! UBND = UPPER BOUND (UBOUND EST UN MOT RESERVE PAR LE LANGAGE) 

! VERIFICATION
      LBND = 0
      UBND = 0
      if(.not. MD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'getMeshVarUnknownRange')
         return
      endif

! EVALUATION 
      err = OK()
      select case(trim(var))  
      case('I')
         LBND = 0        
         do i = 1, MAXELVAR
            LBND = LBND + MD%Var(i)%nbUnknown
         enddo
         UBND = LBND + MD%INbUnknown
         LBND = LBND + 1
         
         err = OK()         
      
      case default      
         ID  = getVarID(var,err)
         if(err == 0)then            
            LBND = 0            
            do i = 1, ID-1
               LBND = LBND + MD%Var(i)%nbUnknown
            enddo
            UBND = LBND + MD%Var(ID)%nbUnknown
            LBND = LBND + 1
            
         endif
      end select

      return
      end subroutine getMeshVarUnknownRange
!======================================================================!
!                                                                      !
!======================================================================!
      integer function ReadDim(err)
      implicit none 
! ARGUMENT(S)
      integer, intent(out)                      :: err 

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''
      integer                                   :: i            = 0

! ACQUISITION DU NOBBRE DE NOEUDS GEOMETRIQUES DU MAILLAGE
      rewind(IOS_MESH)
      do i = 1, 3 
         read(IOS_MESH,*) buffer
         if(trim(buffer) == 'End') then
            err = END_OF_FILE_ERR() 
            call WriteErrMessage(err, 'ReadDim')
            return
         endif 
      enddo 

      if(trim(buffer) == 'Vertices')then
         rewind(IOS_MESH)
         read(IOS_MESH,*) buffer
         read(IOS_MESH,*) buffer, ReadDim
      else
         rewind(IOS_MESH)
         read(IOS_MESH,*) buffer
         read(IOS_MESH,*) buffer
         read(IOS_MESH,*) ReadDim
      endif

      err = OK()
      return
      end function ReadDim
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ReadNode(MD, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''

      integer                                   :: i            = 0
      integer                                   :: nbGeoNode    = 0
      double precision, dimension(3)            :: coord        = 0.0d0

! ATTENTION, IL FAUT CHARGER ET CORRIGER LA CONNECTIVITE
! AINSI QU'EFFECTUER LA CONSTRUCTION DES GRAPHES AVANT.
! ALLOCATION DE LA TABLE COORD     
      allocate(MD%coord(3,MD%nbNode), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'ReadNode')
         return
      endif

! ACQUISITION DU NOBBRE DE NOEUDS GEOMETRIQUES DU MAILLAGE
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer
      do while(trim(buffer) /= 'Vertices')
         if(trim(buffer) == 'End') then
            err = END_OF_FILE_ERR()
            call WriteErrMessage(err, 'ReadNode')
            return
         endif 
         read(IOS_MESH,*) buffer
      enddo

      if(trim(buffer) == 'Vertices') then
         read(IOS_MESH,*) nbGeoNode
      endif

! ACQUISIITON DE LA LISTE DES NOUEDS GEOMETRIQUES
      do i=1, nbGeoNode
         read(IOS_MESH,*) coord(:)
         if(MD%renum(i) /= 0)then
            MD%coord(:,MD%renum(i)) = coord(:)
         endif
      enddo

      err = OK()
      return
      end subroutine ReadNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getNbGeoNodeFromFile(err)
      implicit none 
! ARGUMENT(S)
      integer, intent(out)                      :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''

! ACQUISITION DU NOBBRE DE NOEUDS GEOMETRIQUES DU MAILLAGE
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer
      do while(trim(buffer) /= 'Vertices')
         if(trim(buffer) == 'End') then
            getNbGeoNodeFromFile = 0
            err = END_OF_FILE_ERR()
            call WriteErrMessage(err, 'getNbGeoNodeFromFile')
            return
         endif 
         read(IOS_MESH,*) buffer
      enddo

      if(trim(buffer) == 'Vertices') then
         read(IOS_MESH,*) getNbGeoNodeFromFile
      endif

      return
      end function getNbGeoNodeFromFile
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ReadConnect(MD, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''

      integer                                   :: i            = 0 
      integer                                   :: nbElNode     = 0
      integer                                   :: nbElVect     = 0
      integer                                   :: nbElVert     = 0
      integer                                   :: nbElDNode    = 0

! INITIALISATION
! ON RECCUPERE LES CARACTERISTIQUES DE L'ELEMENT DE REFERENCE
      nbElNode = GetVarElNbNode(MD%ED, '',err)
      nbElVect = getVarElNbVect(MD%ED, '', err)
      nbElVert = getElNbVert(MD%ED, err)
      nbElDNode= GetVarElNbDNode(MD%ED, '',err)

! RECHERCHE ET ACQUISITION DE LA DIMENSION ET DU NOMBRE D'ELEMENT
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer
      do while(trim(buffer) /= 'Tetrahedra')
         if(trim(buffer) == 'End') then
            err = END_OF_FILE_ERR()
            call WriteErrMessage(err, 'ReadConnect')
            return
         endif 
         read(IOS_MESH,*) buffer
      enddo

      if(trim(buffer) == 'Tetrahedra') then
         read(IOS_MESH,*) MD%nbElement
      endif

! ALLOCATION DE LA TABLE CONNECT
      allocate(MD%connect(nbElNode+nbElVect+nbElDNode, MD%nbElement),
     &               stat = err)
      if(err == 0) allocate(MD%elChecked(MD%nbElement), stat = err)
      if(err==0) allocate(MD%ElTag(MD%nbElement), stat = err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'ReadConnect')
         return 
      endif

! ACQUISITION DE LA CONECTIVITE DES Element
      do i=1, MD%nbElement
         read(IOS_MESH,*) MD%connect(1:nbElVert,i), MD%ElTag(i)
         if(MD%NbElTag < MD%ElTag(i)) MD%NbElTag=MD%ElTag(i)
      enddo

      err = OK()
      return
      end subroutine ReadConnect
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ConnectAnalyse(MD, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE()
      integer                                   :: nbVert       = 0
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: newNum       = 0
      integer                                   :: nbGeoNode    = 0

! ACQUISITION DU NOMBRE DE NOEUDS GEOMETRIQUES
      nbGeoNode = getNbGeoNodeFromFile(err)
      if(err /= 0) return

! ALLOCATION
      allocate(MD%renum(nbGeoNode), stat = err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'ConnectAnalyse')
      endif 

      call IZEROS(nbGeoNode, MD%renum)

! ANALYSE DU TABLEAU DE CONNECTIVITE, ELIMINATION DES NOEUDS
! INUTILISES ET RENUMEROTATION DES NOEUDS RESTANT (SI NECESSAIRE)

! ACQUISITION DU NOMBRE DE SOMMETS DE L'ELEMENT DE REFERENCE UTILISE
      nbVert   = getElNbVert(MD%ED, err)

! ANALYSE
! VERIFICATION DES NOEUDS UTILISES
      do i = 1, MD%nbElement
         do j = 1, nbVert
            MD%renum(MD%connect(j,i)) = 1
         enddo
      enddo 

! VERIFICATION DE LA NUMEROTATION 
      newNum = 0
      do i =1, nbGeoNode
         if(MD%renum(i) /= 0)then
            newNum = newNum + 1
            MD%renum(i) = newNum

         else
            MD%isRenum = .true.
         endif
      enddo

! ATTRIBUTION DU NOMBRE DE NOEUD GEOMETRIQUE
      if(MD%isRenum)then
         MD%nbGeoNode = newNum
      else
         MD%nbGeoNode = nbGeoNode
      endif

      err = OK()
      return
      end subroutine ConnectAnalyse
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ConnectRenum(MD, err)
      implicit none
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE()
      integer                                   :: nbVert       = 0
      integer                                   :: i            = 0
      integer                                   :: j            = 0

! ACQUISITION DU NOMBRE DE SOMMETS DE L'ELEMENT DE REFERENCE UTILISE
      nbVert   = getElNbVert(MD%ED, err)

! RENUMEROTATION DE LA CONNECTIVITE
      if(MD%isRenum)then
         do i = 1, MD%nbElement
            do j = 1, nbVert
               MD%connect(j,i) = MD%renum(MD%connect(j,i))
            enddo
         enddo
      endif

      err = OK()
      return
      end subroutine ConnectRenum
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FillConnect(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: m            = 0
      integer                                   :: elNbVert     = 0

      integer                                   :: elNbEdgeNode = 0 
      integer                                   :: EdgeId       = 0
      integer                                   :: EdgeVectId   = 0
      integer, dimension(:,:), pointer          :: elEdgeGraph  =>NULL()
      integer                                   :: elNbEdge     = 0

      integer                                   :: elNbFaceNode = 0
      integer                                   :: FaceId       = 0
      integer                                   :: FaceVectId   = 0
      integer, dimension(:,:), pointer          :: elFaceGraph  =>NULL()
      integer                                   :: elNbFace     = 0
      integer                                   :: elNbFaceVert = 0

      integer                                   :: elNbIntNode  = 0

      integer                                   :: vert1        = 0
      integer                                   :: vert2        = 0
      integer, dimension(3)                     :: vert         = 0 
      
      integer                                   :: elNbEdgeVect = 0
      integer                                   :: elNbFaceVect = 0

      integer                                   :: elNbVertDNode= 0
      integer                                   :: elNbEdgeDNode= 0
      integer                                   :: elNbFaceDNode= 0
      integer                                   :: elNbIntDNode = 0

      integer                                   :: EdgeNodeOffset = 0
      integer                                   :: FaceNodeOffset = 0
      integer                                   :: IntNodeOffset  = 0      
      integer                                   :: EdgeVectOffset = 0
      integer                                   :: FaceVectOffset = 0

      integer                                   :: elEdgeNodeOffset = 0
      integer                                   :: elFaceNodeOffset = 0
      integer                                   :: elIntNodeOffset  = 0
      integer                                   :: elEdgeVectOffset = 0
      integer                                   :: elFaceVectOffset = 0      

      integer                                   :: GeoDNodeOffset  = 0
      integer                                   :: EdgeDNodeOffset = 0
      integer                                   :: FaceDNodeOffset = 0
      integer                                   :: IntDNodeOffset  = 0      

      integer                                   :: elGeoDNodeOffset  = 0
      integer                                   :: elEdgeDNodeOffset = 0
      integer                                   :: elFaceDNodeOffset = 0
      integer                                   :: elIntDNodeOffset  = 0

      integer                                   :: EdgeNodeId  = 0
      integer                                   :: FaceNodeId  = 0
      integer                                   :: intNodeNum  = 0
      integer                                   :: GeoNodeId   = 0

! ALLOCATION 
      allocate(MD%EdgeVert(2, MD%nbEdge), stat=err)
      if(err==0) allocate(MD%FaceVert(3,MD%nbFace), stat=err)
      if(err/=0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'FillConnect')
         return
      endif 
      MD%EdgeVert(1,:) = 0
      MD%FaceVert(1,:) = 0

! RECUPERATION D'INFORMATION SUR L'ELEMENT DE REFERENCE
      elNbEdgeNode = getElVarNbEdgeNode(MD%ED, '', err)
      elNbFaceNode = getElVarNbFaceNode(MD%ED, '', err)
      elNbIntNode  = getElVarNbIntNode(MD%ED, '', err)
      
      elNbEdgeVect = getElVarNbEdgeVect(MD%ED, '', err)
      elNbFaceVect = getElVarNbFaceVect(MD%ED, '', err)

      elNbVert     = getElNbVert(MD%ED, err)
      elNbFaceVert = getElNbFaceVert(MD%ED, err)

      elNbEdge     = getElNbEdge(MD%ED, err)
      elNbFace     = getElNbFace(MD%ED, err)

      elNbVertDNode = getElVarNbVertDNode(MD%ED, '', err)
      elNbEdgeDNode = getElVarNbEdgeDNode(MD%ED, '', err)
      elNbFaceDNode = getElVarNbFaceDNode(MD%ED, '', err)
      elNbIntDNode  = getElVarNbIntDNode(MD%ED, '', err)

      call getElEdgeGraph(MD%ED, elEdgeGraph,err)
      call getElFaceGraph(MD%ED, elFaceGraph,err)

! AJOUT DES NOEUDS A DANS CONNECT
!     NOTE : LES NOEUDS ET VECTS SONT DANS DES TABLES DIFFERENTES (MEING)
      EdgeNodeOffset   = MD%nbGeoNode
      FaceNodeOffset   = EdgeNodeOffset + MD%nbEdgeNode
      IntNodeOffset    = FaceNodeOffset + MD%nbFaceNode

      EdgeVectOffset   = 0
      FaceVectOffset   = EdgeVectOffset + MD%nbEdgeVect

      GeoDNodeOffset   = 0
      EdgeDNodeOffset  = GeoDNodeOffset + MD%nbGeoDNode
      FaceDNodeOffset  = EdgeDNodeOffset+ MD%nbEdgeDNode
      IntDNodeOffset   = FaceDNodeOffset+ MD%nbFaceDNode

      elEdgeNodeOffset = elNbVert
      elFaceNodeOffset = elEdgeNodeOffset + elNbEdgeNode*elNbEdge
      elIntNodeOffset  = elFaceNodeOffset + elNbFaceNode*elNbFace
      
      elEdgeVectOffset = elIntNodeOffset  + elNbIntNode
      elFaceVectOffset = elEdgeVectOffset + elNbEdgeVect*elNbEdge

      elGeoDNodeOffset = elFaceVectOffset + elNbFaceVect*elNbFace
      elEdgeDNodeOffset= elGeoDNodeOffset + elNbVert
      elFaceDNodeOffset= elEdgeDNodeOffset+ elNbEdgeDNode
      elIntDNodeOffset = elFaceDNodeOffset+ elNbFaceDNode

      intNodeNum   = 0

      do i=1, MD%nbElement
         
! LES NOEUDS ET LES VECTEURS SUR LES ARRETES
         if(elNbEdgeNode +elNbEdgeVect > 0)then
            do j = 1, elNbEdge
	            vert1  = MD%connect(elEdgeGraph(1,j),i)
               vert2  = MD%connect(elEdgeGraph(2,j),i)
               EdgeId = getGraphEdgeId(MD%EdgeGraph, vert1, vert2, err)
! LES NOEUDS
               if(elNbEdgeNode > 0)then
                  do k = 1, elNbEdgeNode
                     m = elEdgeNodeOffset + (j-1)*elNbEdgeNode + k
                     EdgeNodeId = EdgeNodeOffset
     &                          + (EdgeId-1)*elNbEdgeNode+k
                     MD%connect(m,i) = EdgeNodeId
                  enddo
               endif 
! LES VECTEURS               
               if(elNbEdgeVect > 0)then
                  do k = 1, elNbEdgeVect
                     m = elEdgeVectOffset + (j-1)*elNbEdgeVect + k
                     EdgeVectId = EdgeVectOffset
     &                          + (EdgeId-1)*elNbEdgeVect+k
                     MD%connect(m,i) = EdgeVectId
                     
                     if(MD%EdgeVert(1,EdgeVectId) == 0)then 
                        MD%EdgeVert(:,EdgeVectId) = (/vert1,vert2/)
                        if(vert1 > vert2)then
                           MD%EdgeVert(:,EdgeVectId) = (/vert2,vert1/)
                        endif
                     endif
                  enddo
               endif
            enddo
         endif

! LES NOEUDS ET LES VECTEURS SUR LES FACES
         if(elNbFaceNode + elNbFaceVect > 0 )then
            do j = 1, elNbFace
               vert(1:3) = MD%connect(elFaceGraph(1:3,j),i)            
               FaceId = getGraphFaceId
     &         (
     &         MD%FaceGraph, vert(1:3), err
     &         )
! LES NOEUDS
               if(elNbFaceNode > 0)then
                  do k = 1, elNbFaceNode
                     m = elFaceNodeOffset + (j-1)*elNbFaceNode + k
                     FaceNodeId = FaceNodeOffset
     &                          + (FaceId-1)*elNbFaceNode+k
                     MD%connect(m,i) = FaceNodeId
                  enddo
               endif
! LES VECTEURS
               if(elNbFaceVect > 0)then
                  do k = 1, elNbFaceVect
                     m = elFaceVectOffset + (j-1)*elNbFaceVect + k
                     FaceVectId = FaceVectOffset
     &                          + (FaceId-1)*elNbFaceVect+k
                     MD%connect(m,i) = FaceVectId
                     
                     if(MD%FaceVert(1,FaceVectId) == 0)then
                        MD%FaceVert(:,FaceVectId) = 
     &                  MD%connect(elFaceGraph(:,j),i)
                     endif
                  enddo
               endif
            enddo
         endif
         
! LES NOEUDS INTERIEURS
         if(elNbIntNode > 0)then
            do j = 1, elNbIntNode
               m          = elIntNodeOffset + j
               intNodeNum = (j-1)*MD%nbElement + i
               MD%connect(m,i) = IntNodeOffset + intNodeNum
            enddo
         endif
! LES NOEUDS GEO ASSEMBLES DE FACON DISCONTINUE
         if(elNbVertDNode > 0)then
            do k = 1, elNbVertDNode*elNbVert ! parce que on les numerote comme un a la suite de l autre pour un meme element
               m = elGeoDNodeOffset + k
               GeoNodeId = (i-1)*elNbVertDNode*elNbVert+k 
               MD%connect(m,i) = GeoNodeId 
            enddo
         endif
! LES NOEUDS SUR LES EDGES ASSEMBLES DE FACON DISCONTINUE
         if(elNbEdgeDNode > 0)then
               do k = 1, elNbEdgeDNode*elNbEdge
                  m = elEdgeDNodeOffset + k
                  EdgeNodeId = EdgeDNodeOffset
     &                       + (i-1)*elNbEdgeDNode*elNbEdge+k
                  MD%connect(m,i) = EdgeNodeId
               enddo
         endif 

! LES NOEUDS SUR LES EDGES ASSEMBLES DE FACON DISCONTINUE
         if(elNbFaceDNode > 0)then
            do j = 1, elNbFace
               vert(1:3) = MD%connect(elFaceGraph(1:3,j),i)            
               FaceId = getGraphFaceId
     &         (
     &         MD%FaceGraph, vert(1:3), err
     &         )
               do k = 1, elNbFaceDNode
                  m = elFaceDNodeOffset + (j-1)*elNbFaceDNode + k
                  FaceNodeId = FaceDNodeOffset
     &                       + (FaceId-1)*elNbFaceDNode+k
                  MD%connect(m,i) = FaceNodeId
               enddo
            enddo
         endif
! LES NOEUDS INTERIEURS ASSEMBLES DE FACON DISCONTINUE
         if(elNbIntDNode > 0)then
            intNodeNum = 0
            do j = 1, elNbIntDNode
               m          = elIntDNodeOffset + j
               intNodeNum = intNodeNum + 1
               MD%connect(m,i) = IntDNodeOffset + intNodeNum
            enddo
         endif
      enddo 

      nullify(elEdgeGraph)
      nullify(elFaceGraph)

      err = OK()
      return
      end subroutine FillConnect
!======================================================================!
!                                                                      !
!======================================================================!
! NOTE : EN THEORIE, LES COORDONNEES GEOMETRIQUES SONT SUFFISANTES.
!        TOUTEFOIS, ICI, JE LES METS TOUTES. C'EST SEULEMENT POUR 
!        DES RAISONS D'IMPRESSION. 
      subroutine FillCoord(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: m            = 0
      integer                                   :: elNbVert     = 0
      integer                                   :: elNbNode     = 0
      integer                                   :: elNbDNode    = 0
      integer                                   :: elNbTotNode  = 0
      
      double precision, dimension(3,8)          :: elVert       = 0
      double precision, dimension(:,:), pointer :: elCoord      =>NULL()

      logical, dimension(:), pointer            :: toFill       =>NULL()

! VERIFICATION
      if(MD%nbGeoNode >= MD%nbNode)then
         err = OK()
         return
      endif

! ALLOCATION

      allocate(toFill(MD%nbNode), stat = err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'FillCoord')
      endif 

! INITIALISATION
      toFill(1:MD%nbGeoNode)           = .false.
      toFill(MD%nbGeoNode+1:MD%nbNode) = .true.

! RECUPERATION D'INFORMATION SUR L'ELEMENT DE REFERENCE
      elNbVert = getElNbVert(MD%ED, err)
      elNbNode = getVarElNbNode(MD%ED, '', err)
      elNbDNode= getVarElNbDNode(MD%ED, '', err)
      elNbTotNode = elNbNode + elNbDNode

      call getElCoord(MD%ED, elCoord,err)

! AJOUT DES NOEUDS A DANS COORD
      do i=1, MD%nbElement
         do j = elNbVert+1, elNbTotNode
            m = MD%connect(j,i)
            if(j>elNbNode) m = m + MD%nbNode - elNbDNode*MD%nbElement 
            do k = 1, elNbVert
               elVert(1:3,k) = MD%coord(1:3,MD%connect(k,i))
            enddo

            if(toFill(m))then
               call el2ElK
     &         (
     &         elCoord(:,j),elVert(1:3,1:elNbVert),MD%coord(:,m),err
     &         )
               toFill(m) = .false.
            endif
         enddo
      enddo 

      nullify(elCoord)

! DESALLOCATION
      deallocate(toFill)
      nullify(toFill)

      err = OK()
      return
      end subroutine FillCoord
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PeriodicInitialize(MD,err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: n
      integer                                   :: m
      integer                                   :: l
      integer                                   :: nx 
      integer                                   :: nxt
      integer                                   :: idum

      integer, dimension(3)                     :: vert
      integer                                   :: tag0
      integer                                   :: tag
      integer                                   :: flag
      integer                                   :: el
      integer                                   :: elx
      integer                                   :: elxt
      integer, dimension(4)                     :: elxElxtVert
      integer, dimension(6)                     :: elxElxtEdge
      integer, dimension(4)                     :: elxElxtFace
      integer, dimension(32)                    :: stack 
      integer                                   :: top
      integer, dimension(3)                     :: vertElx
      integer, dimension(3)                     :: vertElxt

      double precision, dimension(3)            :: x
      double precision, dimension(3)            :: xt
      double precision, dimension(3)            :: dx
      logical                                   :: notFound
      
      integer                                   :: newNbNode
      integer                                   :: newNbVect

      logical, dimension(:), pointer            :: unused       =>NULL()
      double precision, parameter               :: distTol = 1.0d-13
      
      integer, dimension(:,:), pointer          :: NodeToMerge => NULL()
      integer, dimension(:,:), pointer          :: VectToMerge => NULL()
      
      integer, dimension(:,:), pointer          :: elEdgeGraph
      integer, dimension(:,:), pointer          :: elFaceGraph
      integer                                   :: elNbFace     = 0
      integer                                   :: elNbEdge     = 0
      integer                                   :: elNbNode     = 0

      
      integer                                   :: elNbEdgeNode = 0 

      integer                                   :: elNbVert     = 0

      integer                                   :: elNbFaceNode = 0
      integer                                   :: elNbFaceVert = 0

      integer                                   :: elNbIntNode  = 0

      integer                                   :: elNbEdgeVect = 0
      integer                                   :: elNbFaceVect = 0

      integer                                   :: elEdgeNodeOffset = 0
      integer                                   :: elFaceNodeOffset = 0
      integer                                   :: elIntNodeOffset  = 0
      integer                                   :: elEdgeVectOffset = 0
      integer                                   :: elFaceVectOffset = 0        

! RECUPERATION DES DONNEES NECESSAIRES DANS ELEMENT
      elNbEdgeNode = getElVarNbEdgeNode(MD%ED, '', err)
      elNbFaceNode = getElVarNbFaceNode(MD%ED, '', err)
      elNbIntNode  = getElVarNbIntNode(MD%ED, '', err)
      
      elNbEdgeVect = getElVarNbEdgeVect(MD%ED, '', err)
      elNbFaceVect = getElVarNbFaceVect(MD%ED, '', err)

      elNbVert     = getElNbVert(MD%ED, err)
      elNbFaceVert = getElNbFaceVert(MD%ED, err)

      elNbEdge     = getElNbEdge(MD%ED, err)
      elNbFace     = getElNbFace(MD%ED, err)
      elNbNode     = getVarElNbNode(MD%ED,'',err)

      call getElEdgeGraph(MD%ED, elEdgeGraph,err)
      call getElFaceGraph(MD%ED, elFaceGraph,err)

! NAVIGATION DANS CONNECT
      elEdgeNodeOffset = elNbVert
      elFaceNodeOffset = elEdgeNodeOffset + elNbEdgeNode*elNbEdge
      elIntNodeOffset  = elFaceNodeOffset + elNbFaceNode*elNbFace
      
      elEdgeVectOffset = elIntNodeOffset  + elNbIntNode
      elFaceVectOffset = elEdgeVectOffset + elNbEdgeVect*elNbEdge

! INITIALISATION
!       MD%isPerCnd = .false.

      flag = 0 
      x = 0.0d0

! ALLOCATIONS
! NOTE : TOUTES LES ALLOCATIONS SONT SURESTIMEES
      allocate(NodeToMerge(4,MD%nbNode+1), stat=err)
      if(err==0) allocate(unused(MAX(MD%nbNode,MD%nbVect)+1), stat=err)
      if(err==0) allocate(VectToMerge(3,MD%nbVect+1))  
      if(err==0) allocate(MD%MergedNode(MD%nbNode+1))
      if(err==0) allocate(MD%MergedVect(MD%nbVect+1))
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,  'PeriodicInitialize')
         return
      endif
      
! Initialisation
      do i = 1, MD%nbNode
         MD%MergedNode(i) = i
         NodeToMerge(:,i) = 0
      enddo 
      
      do i = 1, MD%nbVect
         MD%MergedVect(i) = i
         VectToMerge(:,i) = 0
      enddo
      
! ACQUISITION DES DONNEES POUR LES CONTRAINTES DIRECTIONNELLES
! FORMAT DE DIRCNDDATA:
! INDICE SOMMET1 SOMMET2 SOMMET3 / NUMERO DE ELEMENT / TAG
! L'INDICE DES SOMMETS REFERE A LA TABLE DES COORDONNEES
      el = 1
      do i = 1 , MD%nbSurfEL
         vert(1:3) = MD%SurfElTag(1:3,i)
         elx       = MD%SurfElTag(4,i)
         tag0      = MD%SurfElTag(5,i)

         x = MD%coord(:,vert(1))
     &     + MD%coord(:,vert(2))
     &     + MD%coord(:,vert(3))

         x = x/3.0d0
   
         call PeriodicCondition(tag0, x, xt, flag)

         if(flag > 0)then
            MD%isPeriodic = .true.
! IDENTIFICATION DE L'ELEMENT CONTENANT LES POINTS "PERIODIQUES"
            elxt = MeshPointLocalize(MD, xt, el, err)
            el   = elxt
            if(elxt == 0)then
               err = DOMAIN_ERR()
               call WriteErrMessage(err, 'PeriodicInitialize')
               stop
            endif

! ASSOCIATION DES SOMMETS
            vertElx     = 0
            vertElxt    = 0
            elxElxtVert = 0
            do k = 1, elNbVert
               x = MD%coord(:,MD%connect(k,elx))
               call PeriodicCondition(tag0, x, xt, flag) 
               
               j = 0
               notFound = .true.               
               do while(notFound .and. j < elNbVert)
                  j = j + 1
                  dx = xt - MD%coord(:,MD%connect(j,elxt))              
                  if(MAXVAL(ABS(dx))<distTol) then
                     elxElxtVert(k)=j
                     notFound = .false.
                  endif
               enddo

               j = 0
               notFound = .true.               
               do while(notFound .and. j < 3)
                  j = j + 1
                  dx = x - MD%coord(:,vert(j))
                  if(MAXVAL(ABS(dx))<distTol) notFound = .false.
               enddo
               if(notFound) elxElxtVert(k) = 0              
            enddo 
            
! ASSOCIATION DES ARRETES
            vertElx     = 0
            vertElxt    = 0
            elxElxtEdge = 0
            
            do k = 1, elNbEdge
               vertElx(1)  = elEdgeGraph(1,k)
               vertElx(2)  = elEdgeGraph(2,k)
               
               vertElxt(1) = elxElxtVert(vertElx(1))
               vertElxt(2) = elxElxtVert(vertElx(2))
               
               if(MIN(vertElxt(1),vertElxt(2))>0)then
                  if(vertElxt(1) > vertElxt(2))then
                     idum = vertElxt(2)
                     vertElxt(2) = vertElxt(1)
                     vertElxt(1) = idum
                  endif
                  
                  j = 0
                  notFound = .true.
                  
                  do while(notFound .and. j < elNbEdge)
                     j = j + 1
                     if(vertElxt(1) == elEdgeGraph(1,j) .and.
     &                  vertElxt(2) == elEdgeGraph(2,j))then 
                        elxElxtEdge(k) = j
                        notFound = .false.
                     endif
                  enddo
               endif
            enddo
            
! ASSOCIATION DES FACES
            vertElx     = 0
            vertElxt    = 0
            elxElxtFace = 0
            
            do k = 1, 4
               vertElx(1)  = elFaceGraph(1,k)
               vertElx(2)  = elFaceGraph(2,k)
               vertElx(3)  = elFaceGraph(3,k)
               
               vertElxt(1) = elxElxtVert(vertElx(1))
               vertElxt(2) = elxElxtVert(vertElx(2))
               vertElxt(3) = elxElxtVert(vertElx(3))
               
               if(MINVAL(vertElxt(1:3))>0)then
                  call iqsort(vertElxt, 1, 3)
                  
                  j = 0
                  notFound = .true.
                  
                  do while(notFound .and. j < 4)
                     j = j + 1
                     if(vertElxt(1) == elFaceGraph(1,j) .and.
     &                  vertElxt(2) == elFaceGraph(2,j) .and.
     &                  vertElxt(3) == elFaceGraph(3,j))then 
                        elxElxtFace(k) = j
                        notFound = .false.
                     endif
                  enddo
               endif
            enddo 
            
! LISTE DES SOMMETS A CONTRACTER
            do k = 1, elNbVert
               if(elxElxtVert(k) /= 0)then 
                  nx  = MD%connect(k,elx)
                  nxt = MD%connect(elxElxtVert(k),elxt)
    
                  call addNodeToMerge(NodeToMerge,nx,nxt, err)
                  call addNodeToMerge(NodeToMerge,nxt,nx, err)                                 
               endif
            enddo 
            
! LISTE DES NOEUDS ET DES VECTEURS SUR LES ARRETES A CONTRACTER
            do j = 1, elNbEdge
               if(elxElxtEdge(j) /= 0)then
! LES NOEUDS
                  if(elNbEdgeNode > 0)then
                     do k = 1, elNbEdgeNode
                        m  = elEdgeNodeOffset + (j-1)*elNbEdgeNode + k
                        nx = MD%connect(m,elx)
                        x  = MD%coord(:,nx)
                        call PeriodicCondition(tag0, x, xt, flag)
                        
                        n = 0 
                        m = elEdgeNodeOffset + 
     &                     (elxElxtEdge(j)-1)*elNbEdgeNode 
                        notFound = .true.
                        do while(notFound .and. n < elNbEdgeNode)
                           n   = n + 1
                           m   = m + 1
                           nxt = MD%Connect(m,elxt)
                           dx = xt - MD%Coord(:,nxt)
                           if(MAXVAL(ABS(dx))<distTol)then
                             notFound=.false.
                             call addNodeToMerge(NodeToMerge,nx,nxt,err)
                             call addNodeToMerge(NodeToMerge,nxt,nx,err)
                           endif 
                        enddo
                     enddo 
                  endif 
! LES VECTEURS               
                  if(elNbEdgeVect > 0)then
                     do k = 1, elNbEdgeVect
                        m  = elEdgeVectOffset + (j-1)*elNbEdgeVect + k
                        nx = MD%connect(m,elx)     
                        
                        m   = elEdgeVectOffset + 
     &                       (elxElxtEdge(j)-1)*elNbEdgeVect + k
                        nxt = MD%connect(m,elxt)
                     
                        call addVectToMerge(VectToMerge,nx,nxt,err)
                        call addVectToMerge(VectToMerge,nxt,nx,err)
                     enddo
                  endif
               endif
            enddo     
            
! LISTE DES NOEUDS ET DES VECTEURS SUR LES FACES A CONTRACTER
            do j = 1, elNbFace
               if(elxElxtFace(j) /= 0)then
! LES NOEUDS
                  if(elNbFaceNode > 0)then
                     do k = 1, elNbFaceNode
                        m  = elFaceNodeOffset + (j-1)*elNbFaceNode + k
                        nx = MD%connect(m,elx)
                        x  = MD%coord(:,nx)
                        call PeriodicCondition(tag0, x, xt, flag)
                        
                        n = 0 
                        m = elFaceNodeOffset + 
     &                     (elxElxtFace(j)-1)*elNbFaceNode 
                        notFound = .true.
                        do while(notFound .and. n < elNbFaceNode)
                           n   = n + 1
                           m   = m + 1
                           nxt = MD%Connect(m,elxt)
                           dx = xt - MD%Coord(:,nxt)
                           if(MAXVAL(ABS(dx))<distTol)then
                             notFound=.false.
                             call addNodeToMerge(NodeToMerge,nx,nxt,err)
                             call addNodeToMerge(NodeToMerge,nxt,nx,err)
                           endif 
                        enddo
                     enddo 
                  endif 
! LES VECTEURS               
                  if(elNbFaceVect > 0)then
                     do k = 1, elNbFaceVect
                        m  = elFaceVectOffset + (j-1)*elNbFaceVect + k
                        nx = MD%connect(m,elx)     
                        
                        m   = elFaceVectOffset + 
     &                       (elxElxtFace(j)-1)*elNbFaceVect + k
                        nxt = MD%connect(m,elxt)
                     
                        call addVectToMerge(VectToMerge,nx,nxt,err)
                        call addVectToMerge(VectToMerge,nxt,nx,err)
                     enddo
                  endif
               endif
            enddo               
         endif        
      enddo
      
! CONTRACTION DES NOEUDS
      do i = 1, MD%nbNode
         unused(i) = .true.
      enddo 
      newNbNode = 0 
      do i = 1, MD%nbNode
         if(unused(i))then 
            newNbNode  = newNbNode + 1
            top        = 1
            stack(top) = i
            
            do while(top > 0)
               n   = stack(top)
               top = top - 1
               
               MD%MergedNode(n) = i
               unused(n)        = .false.
               
               do j = 1, NodeToMerge(4,n)
                  if(unused(NodeToMerge(j,n)))then
                     top                      = top + 1
                     stack(top)               = NodeToMerge(j,n)
                     unused(NodeToMerge(j,n)) = .false.
                  endif
               enddo
            enddo
         endif
      enddo
      
! CONTRACTION DES VECTEURS
      do i = 1, MD%nbVect
         unused(i) = .true.
      enddo 
      newNbVect = 0
      do i = 1, MD%nbVect
         if(unused(i))then 
            newNbVect  = newNbVect + 1
            top        = 1
            stack(top) = i
            
            do while(top > 0)
               n   = stack(top)
               top = top - 1
               
               MD%MergedVect(n) = i
               unused(n)        = .false.
               
               do j = 1, VectToMerge(3,n)
                  if(unused(VectToMerge(j,n)))then
                     top                      = top + 1
                     stack(top)               = VectToMerge(j,n)
                     unused(VectToMerge(j,n)) = .false.
                  endif
               enddo
            enddo
         endif
      enddo      
      deallocate(NodeToMerge)
      deallocate(VectToMerge)
      deallocate(unused)
      
      nullify(NodeToMerge)
      nullify(VectToMerge)
      nullify(unused)

      err = OK()
      return
      end subroutine PeriodicInitialize   
!======================================================================!
!                                                                      !
!======================================================================!   
      subroutine addNodeToMerge(NodeToMerge,nx,nxt, err)
      implicit none
! ARGUMENTS
      integer, dimension(:,:), pointer, intent(inout) :: NodeToMerge
      integer, intent(in)                             :: nx
      integer, intent(in)                             :: nxt
      integer, intent(out)                            :: err 
      
! VARIABLES
      logical                                   :: notFound
      integer                                   :: m
      integer                                   :: n
      
      notFound = .true.
      m = 0 
      n = NodeToMerge(4,nx)
      do while(notFound .and. m < n)
         m = m + 1
         notFound = .not. (NodeToMerge(m,nx) == nxt)
      enddo 
      if(notFound)then 
         n = n + 1
         if(n>3)then 
            err = LOGIC_ERR()
            call WriteErrMessage(err,'addNodeToMerge')
            return 
         endif 
         NodeToMerge(n,nx) = nxt
         NodeToMerge(4,nx) = n
      endif
      
      err = OK()
      return
      end subroutine addNodeToMerge
!======================================================================!
!                                                                      !
!======================================================================!   
      subroutine addVectToMerge(VectToMerge,nx,nxt, err)
      implicit none
! ARGUMENTS
      integer, dimension(:,:), pointer, intent(inout) :: VectToMerge
      integer, intent(in)                             :: nx
      integer, intent(in)                             :: nxt
      integer, intent(out)                            :: err 
      
! VARIABLES
      logical                                   :: notFound
      integer                                   :: m
      integer                                   :: n
      
      notFound = .true.
      m = 0 
      n = VectToMerge(3,nx)
      do while(notFound .and. m < n)
         m = m + 1
         notFound = .not. (VectToMerge(m,nx) == nxt)
      enddo 
      if(notFound)then 
         n = n + 1
         if(n>3)then 
            err = LOGIC_ERR()
            call WriteErrMessage(err,'addVectToMerge')
            return 
         endif 
         VectToMerge(n,nx) = nxt
         VectToMerge(3,nx) = n
      endif
      
      err = OK()
      return
      end subroutine addVectToMerge          
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CurrentInitialize(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: i
      double precision                          :: ddum

      integer, dimension(3)                     :: vert
      integer                                   :: tag
      integer                                   :: flag
      double precision, dimension(3)            :: N
      integer                                   :: el
      

! COMPTEUR DU NOMBRE DE CONTRAINTES
      integer, dimension(MAXCURRENT)              :: Counter
      
! ALLOCATION
      allocate(MD%IData(MD%nbSurfEL), stat=err)
      if(err == 0) allocate(MD%IFlag(MD%nbSurfEL), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'CurrentInitialize')
         stop
      endif      

! INITIALISATION
      Counter    = 0
      MD%INbDOF  = 0
      MD%INbData = 0
      MD%isCurrent = .false.

      flag = 0 
      N = (/0.0d0, 0.0d0, 0.0d0/)


! CALCUL DU NOMBRE DE DONNEES
      do i = 1 , MD%nbSurfEL
         vert(1:3) = MD%SurfElTag(1:3,i)
         el        = MD%SurfElTag(4,i)
         tag       = MD%SurfElTag(5,i)
         ddum      = Current(tag, 0.0d0, N, flag)

! VERIFICATION
         if(flag > MAXCURRENT)then
            WRITE(IOS_STDOUT,'(A)') 
     &      'DEPASSEMENT DU MAXIMUM DE COURRANTS!'
            WRITE(IOS_STDOUT,'(A)') 
     &      'IL FAUT CHANGER LA VALEUR MAXIMALE DANS LE MODULE MESH.'
            stop
         endif

         if(flag > 0)then
            MD%INbDOF = MAX(MD%INbDOF, flag)
            Counter(flag) = Counter(flag) + 1
            MD%INbData    = MD%INbData + 1
            MD%IData(MD%INbData) = i
            MD%IFlag(MD%INbData) = flag
         endif
      enddo
      MD%isCurrent = (MD%INbDOF > 0)
      
! TEST DE CONSISTENCE      
      do i = 1, MD%INbDOF
         if(counter(i) == 0)then 
            err = FAILURE()
            write(IOS_STDOUT,'(a,1x,i0,1x,a)') 
     &      "Le flag", i, "n'est pas utilise."
            write(IOS_STDOUT,*) counter
            stop
         endif
      enddo       

! NOTE : PAR CONSTRUCTION, IL N'Y AURA AUCUN DEGRE DE LIBERTE CONNU POUR
! LE MULTIPLICATEUR DE LAGRANGE D.

      err = OK()
      return
      end subroutine CurrentInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isCurrent(MD)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD

      isCurrent = MD%isCurrent
      return
      end function isCurrent
!======================================================================!
!                                                                      !
!======================================================================!
      integer function GetMeshCurrentNbData(MD)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD

      GetMeshCurrentNbData = MD%INbData
      return
      end function GetMeshCurrentNbData
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshCurrentData(MD, IData, err)
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:), pointer, intent(out)     :: IData
      integer, intent(out)                            :: err
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(IData)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshFluxData')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      IData => MD%IData

      err = OK()
      return 
      end subroutine getMeshCurrentData     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshCurrentFlag(MD, IFlag, err)
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:), pointer, intent(out)     :: IFlag
      integer, intent(out)                            :: err
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(IFlag)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshFluxFlag')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      IFlag => MD%IFlag

      err = OK()
      return 
      end subroutine getMeshCurrentFlag 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshSurfElTag(MD, SurfElTag, err)
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:,:), pointer, intent(out)   :: SurfElTag
      integer, intent(out)                            :: err
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(SurfElTag)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshSurfElTag')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      SurfElTag => MD%SurfElTag

      err = OK()
      return 
      end subroutine getMeshSurfElTag 
!======================================================================!
!                                                                      !
!======================================================================!
      integer function MeshPointLocalize(MD, x, elNb, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                   :: MD
      double precision, dimension(:), intent(in)      :: x    
      integer, intent(in)                             :: elNb 
      integer, intent(out)                            :: err

! RETOURNE 0 SI AUCUN ELEMENT NE CONTIENT LE POINT.
! RETOURNE N LE NUMERO D'UN ELEMENT CONTENANT LE POINT.

! VARIABLES
      integer                                   :: j
      integer                                   :: v
      integer                                   :: e0
      integer                                   :: e1
      integer                                   :: f
      integer                                   :: maxTry
      integer                                   :: nbEl
      integer                                   :: nbTry
      integer                                   :: nbElFace
      double precision                          :: drand
      double precision, dimension(3)            :: xi
      integer                                   :: nbElVert
      double precision, dimension(3,8)         :: elVert

! ALLOCALION
! RECCUPERATION DU NOMBRE DE SOMMETS D'UN ELEMENT
      nbElVert    = getElNbVert(MD%ED, err)
      nbElFace    = getElnbFace(MD%ED,err)

      MD%elChecked = .false.

! NOMBRE MAXIMAL D'ESSAIS POUR TROUVER UNE FACE
      maxTry = CEILING(LOG(0.01d0)/LOG(1.0d0*(nbElFace-1)/nbElFace))

! INITIALISATION DU GENERATEUR DE NOMBRES ALEATOIRES
      call INIT_RANDOM_SEED()

! INITIALISATION DE L'ELEMENT DE DEPART
      e0 = elNb
      MD%elChecked(e0) = .true.

! RECCUPERATION DES COORD DES SOMMETS DE L'ELEMENT COURANT 
      do j = 1, nbElVert
         v = MD%connect(j,e0)
         elVert(:,j) = MD%coord(:,v)
      enddo

! ON ECRIT LE POINT A LOCALISER DANS LES COORD DE L'ELEMENT DE REFERENCE
      call elK2el(x, elVert, xi, err)

! ON REGARDE SI L'ELEMENT CONTIENT LE POINT (I.E. f==0) , SINON 
! ON REGARDE DANS L'ELEMENT ADJASCENT A LA FACE f
      f = getElFaceDirection(MD%ED, xi, err)

! NOMBRE D'ELEMENTS VISITES
      nbEl = 1

      do while(f /= 0 .and. nbEl <= MD%nbElement)
! NO. DE L'ELEMENT ADJASCENT A LA FACE f
         e1 = MD%Neighbor(e0,f,1) 

! S'IL N'Y A PAS DE VOISINS
! LE CARACTERE ALEATOIRE EST CHOISI POUR EVITER LA BOUCLE INFINIE
         nbTry = 0
         do while(e1==0 .and. nbTry <= maxTry)
            call RANDOM_NUMBER(drand)
            f  = MOD(CEILING(drand*nbElFace),nbElFace) + 1
            e1 = MD%Neighbor(e0,f,1)
            nbTry = nbTry + 1
         enddo

! ON EST CERTAIN A 99% QU'ON A ESSAYE CHACUNE DES FACES ;-)
         if(nbTry > maxTry) then 
! CA NE DEVRAIT JAMAIS ARRIVER, CAR LE MAILLAGE EST CONNEXE.
! EN SOMME, IL Y A AU MOINS UNE FACE QUI A UN ELEMENT ADJASCENT.
            MeshPointLocalize = 0
            return
         endif

! SI ON A DEJA VISITE CET ELEMENT ON TENTE DE PARTIR D'AILLEURS
         if(MD%elChecked(e1)) e1 = 1
         do while(MD%elChecked(e1) .and. e1 < MD%nbElement)
            e1 = e1 + 1
         enddo
         if(.not. MD%elChecked(e1))then
            MD%elChecked(e1) = .true.
            nbEl = nbEl + 1
         else
            nbEl = MD%nbElement + 1
         endif

! ON RECOMMENCE
! RECCUPERATION DES COORDS DES SOMMETS DE L'ELEMENT COURANT 
         do j = 1, nbElVert
            v = MD%connect(j,e1)
            elVert(:,j) = MD%coord(:,v)
         enddo

! ON REGARDE SI L'ELEMENT CONTIENT LE POINT (I.E. f==0) , SINON 
! ON REGARDE DANS L'ELEMENT ADJASCENT A LA FACE f
         call elK2el(x, elVert, xi, err)

         f  = getElFaceDirection(MD%ED, xi, err)
         e0 = e1
      enddo

! DANS CE CAS CI, ON EST QUASI CERTAIN QUE LE POINT EST A L'EXTERIEUR
      if(nbEl > MD%nbElement) then 
         MeshPointLocalize = 0
      else
         MeshPointLocalize = e0
      endif


      err = OK()
      return 
      end function MeshPointLocalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine BuildEdgeGraph(MD, err)
      implicit none
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: vert1        = 0
      integer                                   :: vert2        = 0
      integer, dimension(:,:), pointer          :: elGraph      =>NULL()
      integer                                   :: elNbEdge     = 0
      integer                                   :: nbEdgeNode   = 0

! NETOYAGE
      if(.not. isEmptyEdgeGraph(MD%EdgeGraph))then
         call delEdgeGraph(MD%EdgeGraph, err)
      endif

! NOTE IL SERAIT PLUS EFFICACE DE CREER UNE FCT GRAPHRENUM (A VOIR)

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE ELEMENT
      elNbEdge   = getElNbEdge(MD%ED, err)
      nbEdgeNode = getElVarNbEdgeNode(MD%ED, '', err)

      call getElEdgeGraph(MD%ED, elGraph, err)

! ALLOCATION
      call newEdgeGraph(MD%EdgeGraph, MD%nbGeoNode, err)
      if(err /= OK()) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'BuildEdgeGraph')
         return 
      endif

! CONSTRUCTION DU GRAPHE GLOBALE EN SUIVANT LE GRAPHE 
! DE L'ELEMENT DE REFERENCE
      do i=1, MD%nbElement

         do j =1, elNbEdge
            vert1 = MD%connect(elGraph(1,j),i)
            vert2 = MD%connect(elGraph(2,j),i)

            call addEdge(MD%EdgeGraph, vert1, vert2, err)
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, 'BuildEdgeGraph')
               return 
            endif
         enddo
      enddo

      nullify(elGraph)

      err = OK()
      return
      end subroutine BuildEdgeGraph
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine BuildFaceGraph(MD, err)
      implicit none
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer, dimension(:,:), pointer          :: elFace       =>NULL()
      integer                                   :: elNbFaceVert = 0
      integer                                   :: elNbFace     = 0
      integer, dimension(10)                    :: currFace     = 0

! NETOYAGE
      if(.not. isEmptyFaceGraph(MD%FaceGraph))then
         call delFaceGraph(MD%FaceGraph, err)
      endif

! NOTE IL SERAIT PLUS EFFICACE DE CREER UNE FCT GRAPHRENUM (A VOIR)

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE ELEMENT
      elNbFaceVert = getElNbFaceVert(MD%ED, err)
      elNbFace     = getElNbFace(MD%ED, err)
      call getElFaceGraph(MD%ED, elFace,err)

! ALLOCATION
      call newFaceGraph(MD%FaceGraph, MD%nbGeoNode, elNbFaceVert, err)
      if(err /= OK()) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'BuildFaceGraph')
         return 
      endif

! CONSTRUCTION DU GRAPHE GLOBALE EN SUIVANT LE GRAPHE 
! DE L'ELEMENT DE REFERENCE
      do i=1, MD%nbElement
         do j =1, elNbFace
            do k = 1, elNbFaceVert
               currFace(k) = MD%connect(elFace(k,j),i)
            enddo 
            
            call addFace
     &      (
     &      MD%FaceGraph, currFace(1:elNbFaceVert), j, i, err
     &      )
         enddo
      enddo

      nullify(elFace)

      err = OK()
      return
      end subroutine BuildFaceGraph
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine BuildNodeElement(MD, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: currInd      = 0
      integer                                   :: elNbVert     = 0
      integer, dimension(:), pointer            :: itmp         =>NULL()

! ALLOCATION
      elNbVert = getElNbVert(MD%ED, err)

      allocate(MD%elementList(MD%nbElement*elNbVert), stat=err)
      if(err==0) allocate(MD%nodePtr(MD%nbGeoNode+1), stat=err)
      if(err==0) allocate(itmp(MD%nbElement*elNbVert), stat=err)

      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'BuildNodeElement')
         return
      endif

! CONSTRUCTION DE LA LISTE DES ELEMENTS PARTAGEANT UN NOEUD
      currInd = 0
      do i = 1, MD%nbElement
         do j = 1, elNbVert
            currInd       = currInd + 1
            itmp(currInd) = MD%connect(j,i)

            MD%elementList(currInd) = i
         enddo
      enddo
      call qsortTbl1_Tbl2(itmp, MD%elementList, 1,MD%nbElement*elNbVert)

      currInd = 1
      MD%nodePtr(1) = 1
      do i = 1, MD%nbGeoNode
         do while(i==itmp(currInd) .and. currInd<MD%nbElement*elNbVert)
            currInd = currInd + 1
         enddo
         MD%nodePtr(i+1) = currInd
      enddo
      MD%nodePtr(MD%nbGeoNode+1) = MD%nbElement*elNbVert + 1

      err = OK()
      return
      end subroutine BuildNodeElement
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine BuildSurfaceElement(MD,err)
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: e            = 0
      integer                                   :: tag          = 0
      integer, dimension(3)                     :: vert         = 0
      character(CST_BUFFLEN)                    :: buffer       = '' 
      integer,dimension(:,:),pointer            :: elFaceGraph  =>NULL()
      integer                                   :: j            = 0
      integer                                   :: nbElFace     = 0
      integer, dimension(3)                     :: TempVert     = 0

! RECHERCHE ET ACQUISITION DU NOBBRE D'Element DE SURFACE (INTERFACE)
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer
      do while(trim(buffer) /= 'Triangles')
         if(trim(buffer) == 'End') then
            err = END_OF_FILE_ERR()
            call WriteErrMessage(err, 'BuildSurfaceElement')
            return
         endif 
         read(IOS_MESH,*) buffer
      enddo

      if(trim(buffer) == 'Triangles') then
         read(IOS_MESH,*) MD%nbSurfEL
      endif

      allocate(MD%SurfElTag(5,MD%nbSurfEL), stat=err)
      nbElFace = getElNbFace(MD%ED, err)
      if(err==0) allocate(MD%TagFace(MD%nbElement,nbElFace), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'BuildSurfaceElement')
      endif

! INITIALISATION DE LA TABLE DES TAGS POUR LES FACES
      call getElFaceGraph(MD%ED, elFaceGraph, err)

! CONSTRUCTION DES LA LISTE ELEMENT DE SURFACE ELEMENT TAG
      do i = 1 , MD%nbSurfEL
         read(IOS_MESH,*) vert, tag

         if(MD%isRenum .and. tag /= 0)then
            vert(1) = MD%renum(vert(1))
            vert(2) = MD%renum(vert(2))
            vert(3) = MD%renum(vert(3))
         endif

         e = getGraphFaceEl(MD%FaceGraph, vert, err)

         MD%SurfElTag(1,i) = vert(1)
         MD%SurfElTag(2,i) = vert(2)
         MD%SurfElTag(3,i) = vert(3)
         MD%SurfElTag(4,i) = e
         MD%SurfElTag(5,i) = tag

         do j = 1, nbElFace
            TempVert = MD%connect(elFaceGraph(:,j),e)
            where(TempVert == vert(1))
               TempVert = 0
            endwhere
            where(TempVert == vert(2))
               TempVert = 0
            endwhere
            where(TempVert == vert(3))
               TempVert = 0
            endwhere
            if(maxval(TempVert)==0) MD%TagFace(e,j) = tag
         enddo

      enddo
      nullify(elFaceGraph)
      end subroutine  BuildSurfaceElement
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine AllocNumbrTbl(MD, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: n
      integer                                   :: ID

! ALLOCATION DES TABLES NUMER
      err = OK()
      
      do n = 1, MD%nbVar
         ID = getVarID(MD%VarName(n),err)
         if(err == 0) then 
            allocate(MD%Var(ID)%numbr(MD%Var(ID)%nbDOF), stat=err)
         endif 
         
         if(err /= 0) then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'AllocNumbrTbl')
            return 
         endif
      enddo

! LES MULTIPLICATEUR DE LAGRANGE (POUR LE Flux)
      if(MD%isCurrent)then
         allocate(MD%INumbr(MD%INbDOF+1), stat=err)
         if(err /= OK()) then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'AllocNumbrTbl')
            return 
         endif
         MD%INumbr = 0
      endif


      err = OK()
      return
      end subroutine AllocNumbrTbl
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine buildNumbr(MD, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: flag         = 0
      integer                                   :: currDOF      = 0
      integer                                   :: n            = 0
      integer                                   :: ID           = 0
      integer                                   :: offSet       = 0
      logical                                   :: discTest     =.false.
      integer                                   :: nbUnknownD   = 0

      
! CALCUL DU NOMBRE TOTAL DE DDL ATTRIBUABLES    
      if(MD%isPeriodic)then
         MD%nbDOF = 0
         do n = 1, MD%nbVar
            ID = getVarID(MD%VarName(n), err)
            if(MD%Var(ID)%vect)then 
               do i = 1, MD%Var(ID)%nbDOF
                  if(MD%MergedVect(i)==i) MD%nbDOF = MD%nbDOF + 1
               enddo
            else
               do i = 1, MD%Var(ID)%nbDOF
                  if(MD%MergedNode(i)==i) MD%nbDOF = MD%nbDOF + 1
               enddo
            endif 
         enddo     
      else
         MD%nbDOF = 0
         do n = 1, MD%nbVar
            ID = getVarID(MD%VarName(n), err)
            MD%nbDOF = MD%nbDOF + MD%Var(ID)%nbDOF
         enddo 
         MD%nbDOF =  MD%nbDOF
      endif
      MD%nbDOF = MD%nbDOF + MD%INbDOF             
      currDOF  = MD%nbDOF

! INITIALISATION ET RECHERCHE DES DDL CONNUS
      do n = MD%nbVar, 1, -1
         ID = getVarID(MD%VarName(n),err)

! POUR LES VARIABLES DISCONTINUES (DG) ON CONSIDERE QUE TOUS LES DDL SONT CONNUS
! LES NODES TAGS SE FONT INDEPENDAMMENT DANS BuildSurfaceElement
            call IZEROS(MD%Var(ID)%nbDOF, MD%Var(ID)%numbr(:))
            do i = MD%Var(ID)%nbDOF, 1, -1
               flag = 0
               if(MD%Var(ID)%vect)then
                  if(MD%nbEdgeTag(i) /= 0) then
                     flag = getVectFlag
     &               (
     &               MD%Var(ID)%Name,MD%EdgeTag(:,i),MD%nbEdgeTag(i),
     &               (/0.0d0,0.0d0,0.0d0/)
     &               )
                  endif              
               elseif(.not. MD%Var(ID)%disc)then
                  if(MD%nbNodeTag(i) /= 0)then
                     flag = getNodeFlag
     &               (
     &               MD%Var(ID)%Name,MD%NodeTag(:,i),MD%nbNodeTag(i),
     &               MD%coord(:,i)
     &               )
                  endif                 
               endif
            
               if(flag /= 0) then 
                  if(MD%Var(ID)%vect)then
                     if(MD%MergedVect(i) == i)then
                        MD%Var(ID)%numbr(i) = currDOF
                        currDOF             = currDOF - 1
                        MD%Var(ID)%nbKnown  = MD%Var(ID)%nbKnown + 1
                     endif
                  else
                     if(MD%MergedNode(i) == i)then
                        MD%Var(ID)%numbr(i) = currDOF
                        currDOF             = currDOF - 1
                        MD%Var(ID)%nbKnown  = MD%Var(ID)%nbKnown + 1
                     endif
                  endif
               endif 

               if(MD%Var(ID)%disc)then
                  MD%Var(ID)%numbr(i) = currDOF
                  currDOF             = currDOF - 1  
                  MD%Var(ID)%nbKnown  = MD%Var(ID)%nbKnown + 1
               endif
            enddo
      enddo 
      
      
! NUMEROTATION DES DDL INCONNUS
! POUR LES VARIABLES DISCONTINUES (DG) ON CONSIDERE QUE TOUS LES DDL SONT CONNUS
      if(.not. MD%Var(ID)%disc)then
         MD%nbUnknown = 0
         do n = 1, MD%nbVar
            ID = getVarID(MD%VarName(n),err)
            do j = 1, MD%Var(ID)%nbDOF
               if(MD%Var(ID)%numbr(j) == 0)then
                  if(MD%Var(ID)%vect)then         
                     if(MD%MergedVect(j) == j)then
                        MD%nbUnknown         = MD%nbUnknown         + 1
                        MD%Var(ID)%nbUnknown = MD%Var(ID)%nbUnknown + 1
                        MD%Var(ID)%numbr(j)  = MD%nbUnknown
                     endif
                  elseif(.not. MD%Var(ID)%disc)then
                     if(MD%MergedNode(j) == j)then
                        MD%nbUnknown         = MD%nbUnknown         + 1
                        MD%Var(ID)%nbUnknown = MD%Var(ID)%nbUnknown + 1
                        MD%Var(ID)%numbr(j)  = MD%nbUnknown
                     endif
                  endif
               endif
            enddo 
         enddo
      endif
      
! CONTRACTION DE DDL
      if(MD%isPeriodic)then
         do n = 1, MD%nbVar
            ID = getVarID(MD%VarName(n),err)
            do i = 1, MD%Var(ID)%nbDOF
               if(MD%Var(ID)%vect)then
                  if(MD%MergedVect(i) /= i)then
                     MD%Var(ID)%numbr(i) = 
     &               MD%Var(ID)%numbr(MD%MergedVect(i))
                  endif
               else
                  if(MD%MergedNode(i) /= i)then
                     MD%Var(ID)%numbr(i) = 
     &               MD%Var(ID)%numbr(MD%MergedNode(i))
                  endif
               endif
            enddo
         enddo
      endif 
         
! MULTIPLICATEURS DE LAGRANGE (CONDITIONS DE Flux)
! RAPPEL : PAR CONSTRUCTION, IL N'Y A PAS DE DDLS CONNUS POUR CETTE 
!          VARIABLES
      MD%INbUnknown = 0
      if(MD%isCurrent) then
! I      
         do i =1, MD%INbDOF
            MD%nbUnknown  = MD%nbUnknown  + 1
            MD%INbUnknown = MD%INbUnknown + 1
            MD%INumbr(i)  = MD%nbUnknown
         enddo
      endif       

      err = OK()
      return
      end subroutine buildNumbr
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine addTag(tag, tagList, nbTag, err)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                       :: tag
      integer, dimension(:), intent(inout)      :: tagList
      integer, intent(inout)                    :: nbTag
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      logical                                   :: isTag        =.false.

! VERIFICATION


! AJOUT DU TAG A LA LISTE
      if(nbTag == 0) then 
         nbTag = nbTag + 1
         tagList(nbTag) = tag
      else
         i = 1
         isTag = .false.
         do while((i <= nbTag) .and. (.not. isTag))
            if(tagList(i) == tag) then 
               isTag = .true.
            else
               i = i + 1
            endif
         enddo 

         if( .not. isTag ) then 
            if(size(tagList) <= nbTag) then
               err = RANGE_ERR()
               call WriteErrMessage(err, 'addTag')
               return
            endif 

            nbTag = nbTag + 1
            tagList(nbTag) = tag
         endif 
      endif

      err = OK()
      return 
      end subroutine addTag
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getNodeFlag(var, tagList, nbNodeTag, coord)
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                    :: var
      integer, dimension(:), intent(in)               :: tagList
      integer, intent(in)                             :: nbNodeTag
      double precision, dimension(:), intent(in)      :: coord

! VARIABLE(S)
      integer                                   :: i
      double precision                          :: ddum

! RECHERCHE DU FLAG
      i = 1
      getNodeFlag = 0

      do while(i <= nbNodeTag .and. getNodeFlag==0) 
! DIRICHLET NODAL
         call Dirichlet
     &   (
     &   trim(var), tagList(i), coord, 0.0d0, getNodeFlag, ddum
     &   )      
         i = i + 1
      enddo

      return 
      end function getNodeFlag
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getVectFlag(var, tagList, nbVectTag, coord)
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                    :: var
      integer, dimension(:), intent(in)               :: tagList
      integer, intent(in)                             :: nbVectTag
      double precision, dimension(:), intent(in)      :: coord

! VARIABLE(S)
      integer                                   :: i
      double precision, dimension(3)            :: vdum

! RECHERCHE DU FLAG
      i = 1
      getVectFlag = 0

      do while(i <= nbVectTag .and. getVectFlag==0) 
! DIRICHLET VECTORIEL
         call Dirichlet
     &   (
     &   trim(var), tagList(i), coord, 0.0d0, getVectFlag, vdum
     &   )
         i = i + 1
      enddo

      return 
      end function getVectFlag
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function getNodeSOL(var,tagList,nbTag,coord,t)
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                    :: var
      integer, dimension(:), intent(in)               :: tagList
      integer, intent(in)                             :: nbTag
      double precision, dimension(:), intent(in)      :: coord
      double precision, intent(in)                    :: t

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: flag0
      integer                                   :: flag1
      double precision                          :: dtmp      

! RECHERCHE DU FLAG
      i       = 1
      flag0   = 0
      flag1   = 0
      getNodeSOL  = 0.0d0

! DDL NODALE
      do i = 1, nbTag 
! DIRICHLET NODAL
         call Dirichlet(trim(var), tagList(i), coord, t, flag1, dtmp)
! PRIORITE AU FLAG LE PLUS ELEVE.
! EN D'AUTRES TERMES UNE CONDITION MUNIE D'UN FLAG PLUS ELEVE
! PRIME SUR LES AUTRES.
         if(flag1 > flag0)then
            getNodeSOL = dtmp
            flag0      = flag1
         endif
      enddo

      return 
      end function getNodeSOL
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function getVectSOL
     &   (
     &   var, tagList, nbTag, Quad, Weight, nbQuad, coord1, coord2, t
     &   )
      implicit none 
! ARGUMENT(S)
      
      character(len=*), intent(in)                    :: var
      integer, dimension(:), intent(in)               :: tagList
      integer, intent(in)                             :: nbTag
      double precision, dimension(:,:), intent(in)    :: Quad
      double precision, dimension(:), intent(in)      :: Weight
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: coord1
      double precision, dimension(:), intent(in)      :: coord2
      double precision, intent(in)                    :: t

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      integer                                   :: flag0
      integer                                   :: flag1
      integer                                   :: tag
      double precision, dimension(3)            :: dtmp    
      double precision, dimension(3)            :: vect
      double precision, dimension(3)            :: coord

! RECHERCHE DU FLAG
      i       = 1
      flag0   = 0
      flag1   = 0
      tag     = 0

! DIRICHLET VECTORIEL
      do i = 1, nbTag 
         call Dirichlet(trim(var),tagList(i),coord1,t,flag1,dtmp)
! PRIORITE AU FLAG LE PLUS ELEVE.
! EN D'AUTRES TERMES UNE CONDITION MUNIE D'UN FLAG PLUS ELEVE
! PRIME SUR LES AUTRES.
         if(flag1 > flag0)then
            flag0 = flag1
            tag   = tagList(i)
         endif
      enddo

! ON "PROJECTE" POUR OBTENIR LE COEFFICIENT
      getVectSOL  = 0.0d0
      if(flag0 > 0)then
         vect = coord2 - coord1      
         do k = 1, nbQuad
            coord = coord1 + Quad(1,k)*vect     
            call Dirichlet(trim(var), tag, coord, t, flag0, dtmp)
            
            getVectSOL = getVectSOL 
     &                 + (vect(1)*dtmp(1)
     &                 +  vect(2)*dtmp(2)
     &                 +  vect(3)*dtmp(3))*Weight(k)
         enddo
      endif

      return 
      end function getVectSOL
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine tagAll(MD, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0 
      integer                                   :: tag          = 0
      integer                                   :: elNbEdgeNode = 0
      integer                                   :: elNbFaceNode = 0
      integer                                   :: EdgeNodeOffset = 0
      integer                                   :: FaceNodeOffset = 0
      
      integer                                   :: elNbEdgeVect = 0
      integer                                   :: elNbFaceVect = 0
      integer                                   :: EdgeVectOffset = 0
      integer                                   :: FaceVectOffset = 0
      
      integer                                   :: EdgeId       = 0
      integer                                   :: FaceId       = 0
      integer                                   :: nodeNum      = 0

      integer, dimension(3)                     :: vert         = 0

      character(len=16)                         :: filename
      integer                                   :: c
! ALLOCATION
      allocate(MD%nodeTag(MAXTAG, MD%nbNode), stat=err)
      if(err==0) allocate(MD%edgeTag(MAXTAG, MD%nbEdge), stat=err)
      if(err==0) allocate(MD%faceTag(MAXTAG, MD%nbFace), stat=err)
      if(err==0) allocate(MD%nbNodeTag(MD%nbNode), stat=err)
      if(err==0) allocate(MD%nbEdgeTag(MD%nbEdge), stat=err)
      if(err==0) allocate(MD%nbFaceTag(MD%nbFace), stat=err)

      if(err /= OK()) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'tagAll')
         return 
      endif

! INITIALISATION
      call IZEROS(MD%nbNode, MD%nbNodeTag)
      call IZEROS(MD%nbEdge, MD%nbEdgeTag)
      call IZEROS(MD%nbFace, MD%nbFaceTag)

! RECUPERATION D'INFORMATION SUR L'ELEMENT DE REFERENCE
      elNbEdgeNode = getElVarNbEdgeNode(MD%ED, '', err)
      elNbFaceNode = getElVarNbFaceNode(MD%ED, '', err)

! TAGAGE DES NOEUDS
      EdgeNodeOffset = MD%nbGeoNode
      FaceNodeOffset = EdgeNodeOffset + MD%nbEdgeNode
      do i = 1, MD%nbSurfEL
         vert(1:3) = MD%SurfElTag(1:3,i)
         tag       = MD%SurfElTag(5,i)

! TAGAGE DES NOEUDS GEOMETRIQUES
         if(tag /= 0) then
            call addTag
     &      (
     &      tag,MD%nodeTag(:,vert(1)), MD%nbNodeTag(vert(1)), err
     &      )
            call addTag
     &      (
     &      tag,MD%nodeTag(:,vert(2)), MD%nbNodeTag(vert(2)), err
     &      )
            call addTag
     &      (
     &      tag,MD%nodeTag(:,vert(3)), MD%nbNodeTag(vert(3)), err
     &      )
         endif

! TAGAGE DES NOEUDS SUR LES ARRETES
         if(.not. isEmptyEdgeGraph(MD%EdgeGraph) .and. tag /= 0)then
            EdgeId = getGraphEdgeId(MD%EdgeGraph, vert(1), vert(2), err)
            do k = 1, elNbEdgeNode
               nodeNum = EdgeNodeOffset + (EdgeId-1)*elNbEdgeNode + k
               call addTag
     &         (
     &         tag, MD%nodeTag(:,nodeNum), MD%nbNodeTag(nodeNum), err
     &         )
            enddo
            
            call addTag
     &      (
     &      tag, MD%edgeTag(:,EdgeId), MD%nbEdgeTag(EdgeID), err
     &      )

            EdgeId = getGraphEdgeId(MD%EdgeGraph, vert(2), vert(3), err)
            do k = 1, elNbEdgeNode
               nodeNum = EdgeNodeOffset + (EdgeId-1)*elNbEdgeNode + k
               call addTag
     &         (
     &         tag, MD%nodeTag(:,nodeNum), MD%nbNodeTag(nodeNum), err
     &         )
            enddo
            
            call addTag
     &      (
     &      tag,MD%edgeTag(:,EdgeId), MD%nbEdgeTag(EdgeID), err
     &      )

            EdgeId = getGraphEdgeId(MD%EdgeGraph, vert(3), vert(1), err)
            do k = 1, elNbEdgeNode
               nodeNum = EdgeNodeOffset + (EdgeId-1)*elNbEdgeNode + k
               call addTag
     &         (
     &         tag, MD%nodeTag(:,nodeNum), MD%nbNodeTag(nodeNum), err
     &         )
            enddo
            
            call addTag
     &      (
     &      tag,MD%edgeTag(:,EdgeId), MD%nbEdgeTag(EdgeID), err
     &      )
         endif

! TAGAGE DES NOEUDS SUR LES FACES
         if(.not. isEmptyFaceGraph(MD%FaceGraph) .and. tag /= 0)then
            FaceId = getGraphFaceId(MD%FaceGraph, vert, err)

            do k = 1, elNbFaceNode
               nodeNum = FaceNodeOffset + (FaceId-1)*elNbFaceNode + k
               call addTag
     &         (
     &         tag, MD%nodeTag(:,nodeNum), MD%nbNodeTag(nodeNum), err
     &         )
            enddo
           
            call addTag
     &      (
     &      tag,MD%FaceTag(:,FaceId), MD%nbFaceTag(FaceID), err
     &      )
         endif

      enddo

      err = OK()
      return
      end subroutine tagAll
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine JacobianVerify(MD, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i 
      integer                                   :: j
      integer                                   :: v
      integer                                   :: nbElVert
      double precision, dimension(3,8)          :: vertex
      double precision                          :: jac
      
! PARAMETRE
      double precision, parameter               :: MINJAC = 1.0D-16  


! ALLOCALION
! RECCUPERATION DU NOMBRE DE SOMMETS D'UN ELEMENT
      nbElVert = getElNbVert(MD%ED, err)

! VERIFICATION DE LA POSITIVITE DES JACOBIEN ET CORRECTION SI POSSIBLE
      do i = 1, MD%nbElement
         do j = 1, nbElVert
            v = MD%connect(j,i)
            vertex(1:3,j) = MD%coord(1:3,v)
         enddo
         jac = jacobian(vertex(1:3,1:4), err)

! VERIFICATION
! TETRA DEGENERE
         if(abs(jac) <= MINJAC) then
            err = DOMAIN_ERR()
            call WriteErrMessage(err,'JacobianVerify')
            return
         endif 

! REORIENTATION 
! C'EST DANGEREUX, CAR CA CHANGE POTENTIELLEMENT L'ORDRE DES FACES.
! BREF, IL NE FAUT PAS DECOMMENTER, SAUF SI VOUS SAVEZ EXACTEMENT 
! CE QUE VOUS FAITES.
!          if(jac < 0.0d0)then
!             idum = MD%connect(1,i)
!             MD%connect(1,i) = MD%connect(2,i)
!             MD%connect(2,i) = idum
!          endif
      enddo 

      err = OK()
      return
      end subroutine JacobianVerify
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SomeSetup(MD, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err 

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: c
      integer                                   :: n            = 0
      integer                                   :: idum
      integer                                   :: ID           = 0
      character(len=8)                          :: elType       = ''
      integer                                   :: VarNBElDOF
      integer                                   :: elNbVert
      integer                                   :: elNbEdge
      integer                                   :: elNbFace
      integer                                   :: elNbVertNode
      integer                                   :: elNbEdgeNode
      integer                                   :: elNbFaceNode
      integer                                   :: elNbIntNode

      integer                                   :: elNbEdgeVect
      integer                                   :: elNbFaceVect

      integer                                   :: elNbVertDNode
      integer                                   :: elNbEdgeDNode
      integer                                   :: elNbFaceDNode
      integer                                   :: elNbIntDNode

! RECUPERATION DES DONNEES NECESSAIRES DANS ELEMENT
      elType = getElType(MD%ED, err)

! NOMBRE DE NOEUDS PAR ELEMENT PAR VARIABLE
      elNbVert   = getElNbVert(MD%ED, err)
      elNbEdge   = getElNbEdge(MD%ED, err)
      elNbFace   = getElNbFace(MD%ED, err)

      elNbVertNode = getElVarNbVertNode(MD%ED, '', err)
      elNbEdgeNode = getElVarNbEdgeNode(MD%ED, '', err)
      elNbFaceNode = getElVarNbFaceNode(MD%ED, '', err)
      elNbIntNode  = getElVarNbIntNode(MD%ED, '', err)

! NOMBRE DE VECTEURS PAR ELEMENT PAR VARIABLES     
      elNbEdgeVect = getElVarNbEdgeVect(MD%ED, '', err)
      elNbFaceVect = getElVarNbFaceVect(MD%ED, '', err)

! NOMBRE DE NOEUDS ASSEMBLE INTERIEUREMENT (DG)
      elNbVertDNode = getElVarNbVertDNode(MD%ED, '', err)
      elNbEdgeDNode = getElVarNbEdgeDNode(MD%ED, '', err)
      elNbFaceDNode = getElVarNbFaceDNode(MD%ED, '', err)
      elNbIntDNode  = getElVarNbIntDNode(MD%ED, '', err)

! ON FIXE LE NOMBRE DE NOEUDS SUR LES ARRETES,SUR LES FACES ET INTERNES.
      MD%nbEdge     = getGraphNbEdge(MD%EdgeGraph)
      MD%nbFace     = getGraphNbFace(MD%FaceGraph)

      MD%nbEdgeNode = elNbEdgeNode*MD%nbEdge
      MD%nbFaceNode = elNbFaceNode*MD%nbFace
      MD%nbIntNode  = elNbIntNode*MD%nbElement

          
! ON FIXE LE NOMBRE DE VECTEURS SUR LES ARRETES ET SUR LES FACES
      MD%nbEdgeVect = elNbEdgeVect*MD%nbEdge
      MD%nbFaceVect = elNbFaceVect*MD%nbFace
      
      MD%nbVect     = MD%nbEdgeVect + MD%nbFaceVect

! ON FIXE LE NOMBRE DE NOEUDS SUR LES ARRETES,SUR LES FACES ET INTERNES
! QUI SONT ASSEMBLES DE FACON DISCONTINUE (DG)
      MD%nbGeoDNode = elNbVertDNode*elNbVert*MD%nbElement
      MD%nbEdgeDNode= elNbEdgeDNode*elNbEdge*MD%nbElement
      MD%nbFaceDNode= elNbFaceDNode*elNbFace*MD%nbElement
      MD%nbIntDNode = elNbIntDNode*MD%nbElement

      MD%nbNode     = MD%nbGeoNode   + MD%nbEdgeNode 
     &              + MD%nbFaceNode  + MD%nbIntNode 
     &              + MD%nbGeoDNode  + MD%nbEdgeDNode 
     &              + MD%nbFaceDNode + MD%nbIntDNode

! ALLOCATION
! CES PETITES TABLES PERMETTENT DE REDUIRE LA TAILLE DES
! TABLES DE NUMEROTATION.
      do n = 1, MD%nbVar
         ID         = getVarID(MD%VarName(n),err) 
         VarNBELDOF = getVarNBELDOF(MD%ED, MD%VarName(n),err)
         
         allocate(MD%Var(ID)%Offset(VarNBELDOF), stat=err)
         if(err /= 0) then
            err = MEMORY_ERR()
            call WriteErrMessage(err,'SomeSetup')
            return
         endif
         call IZEROS(VarNBELDOF, MD%Var(ID)%Offset)
      enddo

! ATTRIBUTION DU NOMBRE DE NOEUDS PAR VARIABLE ET PAR TYPE D'ELEMENT
      do n = 1, MD%nbVar
         ID         = getVarID(MD%VarName(n),err)
         VarNBELDOF = getVarNBELDOF(MD%ED, MD%VarName(n),err)
         if(MD%Var(ID)%vect)then
            c = 0
            MD%Var(ID)%nbDOF = 0
            
            idum = getElVarNbEdgeVect(MD%ED,MD%Var(ID)%name,err)            
            if(idum > 0) then
               MD%Var(ID)%nbDOF = MD%Var(ID)%nbDOF + MD%nbEdgeVect
               c = c + idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  MD%Var(ID)%Offset(i) = MD%Var(ID)%Offset(i) 
     &                                 - MD%nbEdgeVect
               enddo
            endif
            
            idum = getElVarNbFaceVect(MD%ED,MD%Var(ID)%name,err)
            if(idum > 0) then
               MD%Var(ID)%nbDOF = MD%Var(ID)%nbDOF + MD%nbFaceVect
               c = c + idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  MD%Var(ID)%Offset(i) = MD%Var(ID)%Offset(i) 
     &                                 - MD%nbFaceVect
               enddo
            endif     


         elseif(MD%Var(ID)%disc)then  ! DG debug
            c=0
            MD%Var(ID)%nbDOF = 0

            idum = getElVarNbVertDNode(MD%ED,MD%Var(ID)%name,err)

            if(idum > 0) then
               MD%Var(ID)%nbDOF = MD%Var(ID)%nbDOF + MD%nbGeoDNode
               c = c + elNbVert*idum   
            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  MD%Var(ID)%Offset(i) = MD%Var(ID)%Offset(i) 
     &                                 - MD%nbGeoDNode
               enddo
            endif 

            idum = getElVarNbEdgeDNode(MD%ED,MD%Var(ID)%name,err)
            if(idum > 0) then
               MD%Var(ID)%nbDOF = MD%Var(ID)%nbDOF + MD%nbEdgeDNode
               c = c + elNbEdge*idum


            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  MD%Var(ID)%Offset(i) = MD%Var(ID)%Offset(i) 
     &                                 - MD%nbEdgeDNode
               enddo 
            endif

            idum = getElVarNbFaceDNode(MD%ED,MD%Var(ID)%name,err)
            if(idum > 0) then
               MD%Var(ID)%nbDOF = MD%Var(ID)%nbDOF + MD%nbFaceDNode
               c = c + elNbFace*idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  MD%Var(ID)%Offset(i) = MD%Var(ID)%Offset(i) 
     &                                 - MD%nbFaceDNode
               enddo
            endif

            idum = getElVarNbIntDNode(MD%ED,MD%Var(ID)%name,err)
            if(idum > 0) then
               MD%Var(ID)%nbDOF = MD%Var(ID)%nbDOF + idum*MD%nbElement
               c = c + idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  MD%Var(ID)%Offset(i) = MD%Var(ID)%Offset(i) 
     &                                 - idum*MD%nbElement
               enddo
            endif

         else
            c = 0
            MD%Var(ID)%nbDOF = 0
            
            idum = getElVarNbVertNode(MD%ED,MD%Var(ID)%name,err)
            if(idum > 0) then
               MD%Var(ID)%nbDOF = MD%Var(ID)%nbDOF + MD%nbGeoNode
               c = c + elNbVert*idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  MD%Var(ID)%Offset(i) = MD%Var(ID)%Offset(i) 
     &                                 - MD%nbGeoNode
               enddo
            endif 

            idum = getElVarNbEdgeNode(MD%ED,MD%Var(ID)%name,err)
            if(idum > 0) then
               MD%Var(ID)%nbDOF = MD%Var(ID)%nbDOF + MD%nbEdgeNode
               c = c + elNbEdge*idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  MD%Var(ID)%Offset(i) = MD%Var(ID)%Offset(i) 
     &                                 - MD%nbEdgeNode
               enddo 
            endif

            idum = getElVarNbFaceNode(MD%ED,MD%Var(ID)%name,err)
            if(idum > 0) then
               MD%Var(ID)%nbDOF = MD%Var(ID)%nbDOF + MD%nbFaceNode
               c = c + elNbFace*idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  MD%Var(ID)%Offset(i) = MD%Var(ID)%Offset(i) 
     &                                 - MD%nbFaceNode
               enddo
            endif

            idum = getElVarNbIntNode(MD%ED,MD%Var(ID)%name,err)
            if(idum > 0) then
               MD%Var(ID)%nbDOF = MD%Var(ID)%nbDOF + idum*MD%nbElement
               c = c + idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  MD%Var(ID)%Offset(i) = MD%Var(ID)%Offset(i) 
     &                                 - idum*MD%nbElement
               enddo
            endif
         endif         
      enddo
     

      err = OK()
      return
      end subroutine SomeSetup
!======================================================================!
!                                                                      !
!======================================================================!     
      subroutine AddMeshOptional(MD,name,err)
! ARGUMENTS
      type(MeshData), intent(inout)             :: MD
      character(len=*), intent(in)              :: name 
      integer, intent(out)                      :: err 
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'AddMeshOptional'
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         message = 'module non initialise'
         call WriteErrMessage(err, from, message)
         return 
      endif 
      
! LES VARIABLES AJOUTEES SONT OBLIGATOIREMENT INTERPOLEES AVEC P1DISC.
! C'EST L'INTERPOLANT LE PLUS SOUPLE, CAR IL PERMET DE CONSTANT PAR
! ELEMENT, LINEAIRE DISC PAR ELEMENT ET LINEAIRE CONTINU PAR ELEMENT.
! BREF, C'EST LE "PLUS MEILLEUR" POUR CETTE TACHE...
      
! CORPS DE LA FONCTION 
      if(MD%nbOpt < MAXOPTIONAL)then
         MD%nbOpt = MD%nbOpt + 1
         
         MD%OptName(MD%nbOpt) = trim(name)
         call ToUpper(MD%OptName(MD%nbOpt))
         
         MD%nbOptDOF = MD%nbOptDOF + 4*MD%nbElement
         err = OK()
      else
         write(IOS_STDOUT,'(A)')
     &   'Capacite des variables optionnelles depassee.'
         write(IOS_STDOUT,'(A)')
     &   'Augmenter la valeur de MAXOPTIONAL du module mesh.'
         err = DOMAIN_ERR()
      endif
      return 
      end subroutine AddMeshOptional
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GetMeshOptName(MD,id,name,err)
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      integer, intent(in)                       :: id
      character(len=*), intent(out)             :: name
      integer, intent(out)                      :: err
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'GetMeshOptional'
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         message = 'module non initialise'
         call WriteErrMessage(err, from, message)
         return 
      endif

      if(id > MD%nbOpt)then 
         err = RANGE_ERR()
         message = 'depassement de contenu de la file'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! LES VARIABLES AJOUTEES SONT OBLIGATOIREMENT INTERPOLEES AVEC P1DISC.
! C'EST L'INTERPOLANT LE PLUS SOUPLE, CAR IL PERMET DE CONSTANT PAR
! ELEMENT, LINEAIRE DISC PAR ELEMENT ET LINEAIRE CONTINU PAR ELEMENT.
! BREF, C'EST LE "PLUS MEILLEUR" POUR CETTE TACHE...      
      
! RETOUR DES INFOS
      name = trim(MD%OptName(id))
      
      err = OK()      
      return
      end subroutine GetMeshOptName   
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbOptional(MD)
! ARGUMENT
      type(MeshData)                            :: MD

! LES VARIABLES AJOUTEES SONT OBLIGATOIREMENT INTERPOLEES AVEC P1DISC.
! C'EST L'INTERPOLANT LE PLUS SOUPLE, CAR IL PERMET DE CONSTANT PAR
! ELEMENT, LINEAIRE DISC PAR ELEMENT ET LINEAIRE CONTINU PAR ELEMENT.
! BREF, C'EST LE "PLUS MEILLEUR" POUR CETTE TACHE...

! CORPS DE LA FONCTION      
      getMeshNbOptional = 0
      if(MD%INITIALIZED) getMeshNbOptional = MD%nbOpt
      
      return
      end function getMeshNbOptional
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbOptDOF(MD)
! ARGUMENT
      type(MeshData)                            :: MD

! LES VARIABLES AJOUTEES SONT OBLIGATOIREMENT INTERPOLEES AVEC P1DISC.
! C'EST L'INTERPOLANT LE PLUS SOUPLE, CAR IL PERMET DE CONSTANT PAR
! ELEMENT, LINEAIRE DISC PAR ELEMENT ET LINEAIRE CONTINU PAR ELEMENT.
! BREF, C'EST LE "PLUS MEILLEUR" POUR CETTE TACHE...

! CORPS DE LA FONCTION      
      getMeshNbOptDOF = 0
      if(MD%INITIALIZED) getMeshNbOptDOF = MD%nbOptDOF
      
      return
      end function getMeshNbOptDOF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WriteCoord(MD,filename,err)
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      character(len=*), intent(in)              :: filename
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: i 
      character(len=CST_BUFFLEN)                :: filename_ext

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'WriteCoord')
         return 
      endif      
      
! ECRITURE DU FICHIER DE COORDONNEES
      filename_ext = trim(filename)//'.crd'
      open(unit=IOS_COORD,file=filename_ext,action='write')

      write(IOS_COORD,
     & '(i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0)') 
     &   MD%nbNode,MD%nbGeoNode,MD%nbEdgeNode,MD%nbFaceNode
     &   ,MD%nbIntNode, MD%nbGeoDNode,MD%nbEdgeDNode,MD%nbFaceDNode
     &   ,MD%nbIntDNode
      
      do i = 1, MD%nbNode
         write(IOS_COORD,'(i0,1x, E23.16,1x,E23.16,1x,E23.16)') 
     &   MD%MergedNode(i), MD%Coord(1:3,i) 
      enddo
      
      close(IOS_COORD)
      
      err = OK()
      return
      end subroutine WriteCoord
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WriteConnect(MD,filename,err)
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      character(len=*), intent(in)              :: filename
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: e
      integer                                   :: i
      integer                                   :: nbElNode
      integer                                   :: nbElVect
      integer                                   :: nbElDNode
      character(len=CST_BUFFLEN)                :: filename_ext
      character(len=CST_BUFFLEN)                :: writeFormat
      
      
 ! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'WriteConnect')
         return 
      endif   
      
! RECUPERATION D'INFO SUR L'ELEMENT UTILISE
      nbElNode = GetVarElNbNode(MD%ED, '',err)
      nbElVect = GetVarElNbVect(MD%ED, '',err)
      nbElDNode= GetVarElNbDNode(MD%ED, '',err)
      
! ECRITURE DU FICHIER DE CONNECTIVITE
      filename_ext = trim(filename)//'.cnct'
      open(unit=IOS_CONNECT,file=filename_ext,action='write')
      
      write(IOS_CONNECT,'(i0,1x,i0,1x,i0,1x,i0)') 
     &   MD%nbElement, nbElNode+nbElDNode, nbElVect, nbElDNode

! CONSTRUCTION DU FORMAT      
      writeFormat = '(i0'
      do i = 2, nbElNode + nbElVect + nbElDNode
         writeFormat = trim(writeFormat)//',1x,i0'
      enddo
      writeFormat = trim(writeFormat)//')'
      
! ECRITURE 
      do e = 1,MD%nbElement
         write(IOS_CONNECT,trim(writeFormat)) MD%Connect(:,e)
      enddo
      close(IOS_CONNECT)
      
      err = OK()
      return
      end subroutine WriteConnect
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WriteVariable(MD,filename,err)
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      character(len=*), intent(in)              :: filename
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: e
      integer                                   :: n
      integer                                   :: nbElNode
      integer                                   :: nbElVect
      integer                                   :: nbElDNode
      character(len=CST_BUFFLEN)                :: filename_ext
      character(len=CST_BUFFLEN)                :: writeFormat

      integer                                   :: nbElVert
      integer                                   :: nbElEdge
      integer                                   :: nbElFace
      integer                                   :: nbVertNode
      integer                                   :: nbEdgeNode
      integer                                   :: nbFaceNode
      integer                                   :: nbIntNode
      integer                                   :: nbEdgeVect
      integer                                   :: nbFaceVect
      integer                                   :: nbVertDNode
      integer                                   :: nbEdgeDNode
      integer                                   :: nbFaceDNode
      integer                                   :: nbIntDNode
       
      integer                                   :: ID 
      integer                                   :: VarNBELDOF
      integer, dimension(:), pointer            :: VArELDOFIND  =>NULL()
      
      integer :: idum

!VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'WriteVariable')
         return 
      endif
     
! STRUCTURE NODALE...
      nbElVert = getElNbVert(MD%ED,err)
      nbElEdge = getElNbEdge(MD%ED,err)
      nbElFace = getElNbFace(MD%ED,err)
      
      nbVertNode = getElVarNbVertNode(MD%ED,'',err)
      nbEdgeNode = getElVarNbEdgeNode(MD%ED,'',err)
      nbFaceNode = getElVarNbFaceNode(MD%ED,'',err)
      nbIntNode  = getElVarNbIntNode(MD%ED,'',err)
      
      nbEdgeVect = getElVarNbEdgeVect(MD%ED,'',err)
      nbFaceVect = getElVarNbFaceVect(MD%ED,'',err)
      
      nbVertDNode= getElVarNbVertDNode(MD%ED,'',err)
      nbEdgeDNode= getElVarNbEdgedNode(MD%ED,'',err)
      nbFaceDNode= getElVarNbFaceDNode(MD%ED,'',err)
      nbIntDNode = getElVarNbIntdNode(MD%ED,'',err)

! NOMBRE DE NOEUDS PAR ELEMENT PAR VARIABLE
      nbElNode = getVarElNbNode(MD%ED,'',err)
      nbElVect = getVarElNbVect(MD%ED,'',err)
      nbElDNode= getVarElNbDNode(MD%ED,'',err)

! ECRITURE DU FICHIER VAR
      filename_ext = trim(filename)//'.var'
      open(unit=IOS_VAR, file=filename_ext, action='write')
      
! STRUCTURE DE L'ELEMENT
      write(IOS_VAR,'(a)') 'TETRA'
      write(IOS_VAR,'(i0,1x,i0,1x,i0)') nbElNode, nbElVect, nbElDNode
      write(IOS_VAR,
     & '(i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0)')
     & nbElVert*nbVertNode, nbElEdge*nbEdgeNode, nbElFace*nbFaceNode,
     & nbIntNode, nbElEdge*nbEdgeVect, nbElFace*nbFaceVect, 
     & nbElVert*nbVertDNode, nbElEdge*nbEdgeDNode, nbElFace*nbFaceDNode,
     & nbIntDNode
     
! LISTE DES VARIABLES
      write(IOS_VAR,'(i0)') MD%nbVar + MD%nbOpt

      do n = 1, MD%nbVar
         ID = getVarID(MD%VarName(n),err)
         VarNBELDOF = getVarNBELDOF(MD%ED,MD%VarName(n),err)
         call getVarELDOFIND(MD%ED,MD%VarName(n), VarELDOFIND,err) 
         
         writeFormat = '(i0'
         do i = 2,VarNBELDOF
            writeFormat = trim(writeFormat)//',1x,i0'
         enddo
         writeFormat = trim(writeFormat)//')'
         
! COMPOSANTE DU CHAMP
         write(IOS_VAR,'(a)') trim(MD%VarName(n))
         write(IOS_VAR,'(a)') 
     &   trim(getVarInterpType(MD%ED,MD%VarName(n),err))
         write(IOS_VAR,'(i0)') VarNBELDOF
         write(IOS_VAR,writeFormat) VarELDOFIND
         
! TABLE DE NUMEROTATION
         write(IOS_VAR,'(i0)') MD%Var(ID)%nbDOF
         do i = 1, MD%Var(ID)%nbDOF
            write(IOS_VAR,'(i0)') MD%Var(ID)%numbr(i) 
         enddo
      enddo
 
      
! LES VARIABLES OPTIONELLES
      idum = MD%nbDOF
      do i = 1, MD%nbOpt
         write(IOS_VAR,'(a)') trim(MD%OptName(i))
         write(IOS_VAR,'(a)') 'P1OPT'
         write(IOS_VAR,'(i0)') 4
         write(IOS_VAR,'(i0,1x,i0,1x,i0,1x,i0)') 1, 2, 3, 4 
         write(IOS_VAR,'(i0)') 4*MD%nbElement
! TABLE DE NUMEROTATION           
         do e = 1,MD%nbElement
            write(IOS_VAR,'(i0)') MD%nbDOF+(e-1)*MD%nbOpt*4+(i-1)*4+1
            write(IOS_VAR,'(i0)') MD%nbDOF+(e-1)*MD%nbOpt*4+(i-1)*4+2
            write(IOS_VAR,'(i0)') MD%nbDOF+(e-1)*MD%nbOpt*4+(i-1)*4+3
            write(IOS_VAR,'(i0)') MD%nbDOF+(e-1)*MD%nbOpt*4+(i-1)*4+4
         enddo           
      enddo
      close(IOS_VAR)

      err = OK()
      return
      end subroutine WriteVariable
!======================================================================!
!                                                                      !
!======================================================================!
      recursive subroutine qsortTbl1_Tbl2(Tbl1, Tbl2, left,right)
      implicit none  
! ARGUMENTS
      integer, dimension(:)                      :: Tbl1
      integer, dimension(:)                      :: Tbl2
      integer                                    :: left
      integer                                    :: right

! VARIABLES
      integer                                    :: i           
      integer                                    :: j           
      integer                                    :: pivot       
      integer                                    :: itmp              

! LE TRI RAPIDE
      if( left < right) then
         i = left
         j = right
         pivot = Tbl1((i+j)/2)

         do while (i <= j)
            do while (Tbl1(i) < pivot) 
               i = i+1
            enddo

            do while (Tbl1(j) > pivot)
               j = j-1
            enddo

! PERMUTATIONS
            if(i <= j) then
! table 1
               itmp    = Tbl1(i)
               Tbl1(i) = Tbl1(j)
               Tbl1(j) = itmp
! table2
               itmp    = Tbl2(i)
               Tbl2(i) = Tbl2(j)
               Tbl2(j) = itmp

               i = i+1
               j = j-1
            endif
         enddo
         call qsortTbl1_Tbl2(Tbl1, Tbl2, left, j)
         call qsortTbl1_Tbl2(Tbl1, Tbl2, i, right)
      endif
      end subroutine qsortTbl1_Tbl2
!======================================================================!
!                                                                      !
!======================================================================!
      recursive subroutine dqsortTbl1_Tbl2(Tbl1, Tbl2, left,right)
      implicit none  
! ARGUMENTS
      double precision, dimension(:)             :: Tbl1
      double precision, dimension(:)             :: Tbl2
      integer                                    :: left
      integer                                    :: right

! VARIABLES
      integer                                    :: i           
      integer                                    :: j           
      double precision                           :: pivot            

      double precision                           :: dtmp      

! LE TRI RAPIDE
      if( left < right) then
         i = left
         j = right
         pivot = Tbl1((i+j)/2)

         do while (i <= j)
            do while (Tbl1(i) < pivot) 
               i = i+1
            enddo

            do while (Tbl1(j) > pivot)
               j = j-1
            enddo

! PERMUTATIONS
            if(i <= j) then
! table 1
               dtmp    = Tbl1(i)
               Tbl1(i) = Tbl1(j)
               Tbl1(j) = dtmp
! table2
               dtmp    = Tbl2(i)
               Tbl2(i) = Tbl2(j)
               Tbl2(j) = dtmp

               i = i+1
               j = j-1
            endif
         enddo
         call dqsortTbl1_Tbl2(Tbl1, Tbl2, left, j)
         call dqsortTbl1_Tbl2(Tbl1, Tbl2, i, right)
      endif
      end subroutine dqsortTbl1_Tbl2
!======================================================================!
!                                                                      !
!======================================================================!
      recursive subroutine qsortPerCnd(el1, el2, x_xt, left,right)
      implicit none  
! ARGUMENTS
      integer, dimension(:)                      :: el1
      integer, dimension(:)                      :: el2
      double precision, dimension(:,:)           :: x_xt
      integer                                    :: left
      integer                                    :: right

! VARIABLES
      integer                                    :: i           
      integer                                    :: j           
      integer                                    :: pivot       
      integer                                    :: itmp        

      double precision                           :: dtmp 
      double precision, dimension(6)             :: xtmp

! LE TRI RAPIDE
      if( left < right) then
         i = left
         j = right
         pivot = el1((i+j)/2)

         do while (i <= j)
            do while (el1(i) < pivot) 
               i = i+1
            enddo

            do while (el1(j) > pivot)
               j = j-1
            enddo

! PERMUTATIONS
            if(i <= j) then
! table 1
               itmp    = el1(i)
               el1(i) = el1(j)
               el1(j) = itmp
! table2
               dtmp   = el2(i)
               el2(i) = el2(j)
               el2(j) = dtmp

               xtmp    = x_xt(:,i)
               x_xt(:,i) = x_xt(:,j)
               x_xt(:,j) = xtmp

               i = i+1
               j = j-1
            endif
         enddo
         call qsortPerCnd(el1, el2, x_xt, left, j)
         call qsortPerCnd(el1, el2, x_xt, i, right)
      endif
      end subroutine qsortPerCnd
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine AllocFluxTbl(MD, ED, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)             :: MD
      type(ElementData), intent(in)             :: ED
      integer, intent(out)                      :: err

! VARIABLE
      character(len=16)                         :: InterpTypeF
      character(len=16)                         :: InterpTypeTau
      integer                                   :: nbElVert
      integer                                   :: nbElEdge

! CHERCHE LE TYPE D'INTERPOLANT DE TAU ET F
      InterpTypeF   = getVarInterpType(ED, 'F', err)
      InterpTypeTau = getVarInterpType(ED, 'T11', err)

! CHERCHE LES INFORMATIONS SUR L'ELEMENT DE REFERENCE
      nbElVert = getElNbVert(ED,err)
      nbElEdge = getElNbEdge(ED,err)

! ALLOCATION DES TABLES
      allocate(MD%FT%faceNumP1(nbElVert*MD%nbElement,4),stat=err)
      if(err==0) allocate(MD%FT%ElNumP1(nbElVert*MD%nbElement,4),
     &                    stat=err)
      if(err==0)then
         if(InterpTypeF=='P2LAGRDG' .OR. InterpTypeTau=='P2LAGRDG')then
            MD%FT%isP2 = .true.
            allocate(MD%FT%faceNumP2((nbElVert+nbElEdge)*MD%nbElement,
     &          4) ,stat=err)
            allocate(MD%FT%ElNumP2((nbElVert+nbElEdge)*MD%nbElement,4)
     &           ,stat=err)
         endif
      endif
      if(err/=0)then
          err = MEMORY_ERR()
          call WriteErrMessage(err,'AllocFluxTbl')
          return
      endif
      err = OK()

      return
      end subroutine AllocFluxTbl
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FluxExtNode(MD,ED,err)
      implicit none
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      type(ElementData), intent(in)                :: ED
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: l
      integer                                   :: nbFace1            
      integer                                   :: nbFace2            
      integer                                   :: nbFace3            
      integer                                   :: nbFace4 
      integer                                   :: neiE
      integer                                   :: neiF
      integer,dimension(:,:),pointer            :: elFaceGraph  =>NULL()
      integer,dimension(:,:),pointer            :: elEdgeGraph  =>NULL()
      double precision,dimension(:,:),pointer   :: ElFCoordCur  =>NULL()
      double precision,dimension(:,:),pointer   :: ElFCoordAss  =>NULL()
      integer                                   :: nbCoord
      double precision,dimension(:,:),pointer   :: elVertCur    =>NULL()
      double precision,dimension(:,:),pointer   :: elVertAss    =>NULL()
      integer                                   :: elOffSet 
      integer                                   :: elPolOffset
      integer                                   :: elNbVert
      integer                                   :: elNbEdgeNode
      integer                                   :: elNbFaceNode
      integer                                   :: elNbIntNode
      integer                                   :: elNbFaceVert
      integer                                   :: elNbEdge
      integer                                   :: elNbFace       
      integer                                   :: elFNbIntNode
      integer                                   :: elTauNbIntNode
      integer                                   :: nbElTotNode
      double precision,parameter                :: tol            =1d-10
      integer,dimension(4)                      :: vectFace
      integer,dimension(4)                      :: vectFaceAssEl
      integer,dimension(4,4)                    :: MappingMat
      integer                                   :: noeud1
      integer                                   :: noeud2
      integer                                   :: position1
      integer                                   :: position2
      integer                                   :: positionNdEdge
      integer,dimension(:),pointer              :: tempVect
      character(len=16)                         :: InterpTypeF
      character(len=16)                         :: InterpTypeTau
      character(len=8)                          :: filename
      integer                                   :: a
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'FluxExtNode')
         return 
      endif 
! ATTENTION : ON CONSIDERE QUE LES NUMEROS DE NOEUD D SE SUIVENT AU SEIN 
!             D'UN MEME ELEMENT

! CREATION DU MAPPING
! Attention : on prend en consideration uniquement un tetrahedre
      MappingMat      = 0
      MappingMat(1,2) = 5
      MappingMat(1,3) = 7
      MappingMat(1,4) = 8
      MappingMat(2,3) = 6
      MappingMat(2,4) = 9
      MappingMat(3,4) = 10
      MappingMat(2,1) = MappingMat(1,2)
      MappingMat(3,1) = MappingMat(1,3)
      MappingMat(4,1) = MappingMat(1,4)
      MappingMat(3,2) = MappingMat(2,3)
      MappingMat(4,2) = MappingMat(2,4)
      MappingMat(4,3) = MappingMat(3,4)

! INITIALISE LES INDICES POUR LES TABLES DE FLUX
      nbFace1 = 1
      nbFace2 = 1
      nbFace3 = 1
      nbFace4 = 1
! RECUPERE LES CARACTERISTIQUES DE L ELEMENT DE REFERENCE
      nbElTotNode = getVarElNbNode(ED,'',err)
      nbElTotNode = nbElTotNode + getVarElNbDNode(ED,'',err)

      elNbEdgeNode = getElVarNbEdgeNode(ED, '', err)
      elNbFaceNode = getElVarNbFaceNode(ED, '', err)
      elNbIntNode  = getElVarNbIntNode(ED, '', err)

      elNbVert     = getElNbVert(ED, err)
      elNbFaceVert = getElNbFaceVert(ED, err)

      elNbEdge     = getElNbEdge(ED, err)
      elNbFace     = getElNbFace(ED, err)

      InterpTypeF   = getVarInterpType(ED, 'F', err)
      InterpTypeTau = getVarInterpType(ED, 'T11', err)

! CALCUL DU OFFSET AU SEIN DE LA CONNECTIVITE POUR UN ELEMENT
! ATTENTION : -POUR LA RENUMEROTATION, ON DOIT AJOUTER 1 PUISQUE ON L 
!              ADDITIONNE AU RESULTAT DE elFaceGraph
!             -LE = EVITE LE PROBLEME DE S'OCCUPER D'AJUSTER LE NOMBRE DE
!              NOEUD INTERIEUR
!             -VU QU'ON VEUT UN MAPPING, ON CHOISIT LA DERNIERE 
!              COMPOSANTE DE TAU (TAU33) POUR CREER LA TABLE DE 
!              CORRESPONDANCE. DE TOUTE MANIERE, LES COMPOSANTES ONT LE 
!              MEME NOMBRE DE DDL
      if(InterpTypeF>=InterpTypeTau)then
         elOffSet = getVarElNbNode(MD%ED,'',err) + 1
      else
         elOffSet = getVarElNbNode(MD%ED,'',err) + 1 
      endif
! ET S'ASSURER QUE P2 PEUT ETRE BIEN CALCULE QUI A ASSEZ DE NOEUDS (SOMMET ET ARRETE)
! IL FAUT CHOISIR LE OFFSET DE SORTE QU'IL COMMENCE AU PLUS RICHE
! APRES DANS LA FONCTION GETFLUXTABLE, ON AJUSTE LE OFFSET POUR L'AUTRE

!  ALLOCATION DES TABLES
      allocate(ElFCoordCur(3,elNbFaceVert),stat=err)
      if(err==0) allocate(ElFCoordAss(3,elNbFaceVert),stat=err)
      if(err==0) allocate(elVertCur(3,elNbVert),stat=err)
      if(err==0) allocate(elVertAss(3,elNbVert),stat=err)
      if(err==0) allocate(tempVect(nbElTotNode-elOffset+1),stat=err)
      if(err/=0)then
          err = MEMORY_ERR()
          call WriteErrMessage(err,'FluxExtNode')
          return
      endif
!  RECUPERE LES TABLES SUR L ELEMENT DE REFERENCE
      call getElFaceGraph(ED, elFaceGraph, err)
      call getElEdgeGraph(ED, elEdgeGraph, err)

! CONSTRUCTION DES NUMEROTATIONS POUR LES FACES
      do i = 1, MD%nbElement
          
         do j = 1, elNbFace
          
!    INITIALISATION DES TABLES DE NUMEROTATION A L ELEMENT AUQUEL
!    APPARTIENT LE NOEUD
!    CECI PERMET DE GERER LES NOEUDS QUI N APPARTIENNENT PAS A LA FACE
!    PENDANT LE CALCUL DE L INTEGRALE SURFACIQUE, ILS SERONT IGNORES PAR 
!    CONSTRUCTION
            MD%FT%faceNumP1((elNbVert*(i-1)+1):  
     &           (elNbVert*(i-1)+elNbVert),j)=
     &                   MD%connect(elOffset:elOffSet+elNbVert-1,i) ! (elOffset:,i)
            MD%FT%ElNumP1((elNbVert*(i-1)+1):  
     &           (elNbVert*(i-1)+elNbVert),j)= i

! ATTENTION : SI P2, ON CONSTRUIT P1 ET A PARTIR DE P1 ON TROUVE LES NOEUDS
!             SUR LES ARRETES CORRESPONDANTS. ON PREND EN CONSIDERATION UN
!             TETRAEDRE.
            
!     ON VA CHERCHER LES SOMMETS
            vectFace = MD%connect(elOffSet:elOffSet+elNbVert-1,i) 
!     ON INITIALISE LES ELEMENTS CORRESPONDANTS A L AUTO-REFERENCE
            vectFaceAssEl = i

            ElFCoordCur = MD%coord(:,MD%connect(elFaceGraph(:,j),i))
!           On identifie l'element qui partage la face
            neiE = MD%neighbor(i,j,1)
            if(neiE==0)then
               neiE=i
               neiF=j
            else
!             On identifie la face qui correspond du point de vue ce cet
!             element
               neiF = MD%neighbor(i,j,2)
            endif
            ElFCoordAss = MD%coord(:,MD%connect(elFaceGraph(:,neiF),
     &                             neiE))

!            On trouve quels noeuds correspondent 
!            ATTENTION : il prend pour acquis des tetraedres...
!            ATTENTION : JE L IMPLEMENTE SEULEMENT POUR P1... A MODIFIER
!                        POUR P2, P3 ,.....
            do l = 1, elNbFaceVert
               if(maxval(abs(ElFCoordAss(:,1)-ElFCoordCur(:,l)))<tol)
     &           then
                  vectFace(elFaceGraph(l,j)) = MD%connect
     &            (
     &            (elFaceGraph(1,neiF)+elOffSet-1),
     &            neiE
     &            )
                  vectFaceAssEl(elFaceGraph(l,j)) = neiE
               elseif(maxval(abs(ELFCoordAss(:,2)-ElFCoordCur(:,l)))<
     &           tol)then
                  vectFace(elFaceGraph(l,j))= MD%connect
     &            (
     &            (elFaceGraph(2,neiF)+elOffSet-1),
     &            neiE
     &            )
                  vectFaceAssEl(elFaceGraph(l,j)) = neiE
               elseif(maxval(abs(ELFCoordAss(:,3)-ElFCoordCur(:,l)))<
     &           tol)then
                  vectFace(elFaceGraph(l,j))= MD%connect
     &            (
     &            (elFaceGraph(3,neiF)+elOffSet-1),
     &            neiE
     &            )
                  vectFaceAssEl(elFaceGraph(l,j)) = neiE
               else
                  err = INVALID_ARG_ERR()
                  call WriteErrMessage(err,'FluxExtNode1')
                  return
               endif
            enddo
            MD%FT%faceNumP1((elNbVert*(i-1)+1):
     &                      (elNbVert*(i-1)+elNbVert),j)= vectFace
            MD%FT%ElNumP1((elNbVert*(i-1)+1):
     &                      (elNbVert*(i-1)+elNbVert),j)= vectFaceAssEl

            if(MD%FT%isP2)then
               MD%FT%faceNumP2(((elNbVert+elNbEdge)*(i-1)+1):
     &                 ((elNbVert+elNbEdge)*(i-1)+elNbVert),j)= vectFace

               MD%FT%ElNumP2(((elNbVert+elNbEdge)*(i-1)+1):
     &            ((elNbVert+elNbEdge)*(i-1)+elNbVert),j)= vectFaceAssEl

!              ON COMPLETE POUR LES NOEUDS SUR LES EDGES
               tempVect = MD%connect(elOffset:nbElTotNode,neiE)

               do l = 1, elNbEdge
                  noeud1 = vectFace(elEdgeGraph(1,l))
                  noeud2 = vectFace(elEdgeGraph(2,l))
!                 LEUR POSITION COLONNE DANS LA LIGNE DE L'ELEMENT DANS 
!                 LE TABLEAU CONNECT
                  position1 = 
     &            maxloc(tempVect,dim=1,mask=(tempVect==noeud1))
                  position2 =
     &            maxloc(tempVect,dim=1,mask=(tempVect==noeud2))

                  if(position1 == 0 .or. position2 ==0)then
                     positionNdEdge = 
     &                   MappingMat(elEdgeGraph(1,l),elEdgeGraph(2,l))
                     MD%FT%faceNumP2
     &                     ((elNbVert+elNbEdge)*(i-1)+elNbVert+l,j) = 
     &                       MD%connect(positionNdEdge+elOffSet-1,i)
                     MD%FT%ElNumP2
     &                     ((elNbVert+elNbEdge)*(i-1)+elNbVert+l,j) = i
                  else

!                 ON CHERCHE LA POSITION DU NOEUD SUR L'ARRETE DANS 
!                 CONNECT. A NOTER, ON PREND EN CONSIDERATION QUE 
!                 L'ELEMENT DU CHAMP DE VITESSE EST PLUS RICHE QUE CELUI
!                 DE F OU TAU.
                     positionNdEdge = MappingMat(position1,position2)

!                 ON TROUVE LE NOEUD ANALOGUE DANS L'ELEMENT ASSOCIE ET
!                 ON L'INSERE

                     MD%FT%faceNumP2
     &                       ((elNbVert+elNbEdge)*(i-1)+elNbVert+l,j) = 
     &               MD%connect(positionNdEdge+elOffSet-1,neiE)
                     MD%FT%ElNumP2
     &                   ((elNbVert+elNbEdge)*(i-1)+elNbVert+l,j) = neiE

                  endif
               enddo
            endif
          enddo

      enddo

!  DESALLOCATION DES TABLES
      if(associated(ElFCoordCur)) deallocate(ElFCoordCur)
      if(associated(ElFCoordAss)) deallocate(ElFCoordAss)
      if(associated(elVertCur)) deallocate(elVertCur)
      if(associated(elVertAss)) deallocate(elVertAss)
      if(associated(tempVect)) deallocate(tempVect)
      nullify(ElFCoordCur)
      nullify(ElFCoordAss)
      nullify(elVertCur)
      nullify(elVertAss)
      nullify(elFaceGraph)
      nullify(tempVect)
      return
      end subroutine FluxExtNode
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshFluxTable
     &           (
     &           W, MD, e, nbElFace, nbPhi, indNodFace, err
     &           ) 
      implicit none 
! ARGUMENT(S)
      integer, dimension(:), intent(inout)          :: W
      type(MeshData), intent(in)                    :: MD
      integer, intent(in)                           :: e
      integer, intent(in)                           :: nbElFace
      integer, intent(in)                           :: nbPhi
      integer, dimension(:,:), intent(inout)        :: indNodFace
      integer, intent(out)                          :: err

! VARIABLE(S)
      integer                                   :: ID
      integer                                   :: i
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'getMeshFluxTable')
         return
      endif

!     FAIRE UN IF POUR TAU OU F
      ID = getVarID('F',err)

      if(err/=0)then
          err = MEMORY_ERR()
          call WriteErrMessage(err,'getMeshFluxTable')
          return
      endif

      do i = 1, nbElFace
!     PASSAGE DES NOEUDS ASSOCIES AUX FACES LOCALEMENT
         if(nbPhi==4)then
            W(1:nbPhi) = MD%FT%faceNumP1
     &                    (nbPhi*(e-1)+1:(nbPhi*(e-1)+nbPhi),i) 
         elseif(nbPhi==10)then
            W(1:nbPhi) = MD%FT%faceNumP2
     &                    (nbPhi*(e-1)+1:(nbPhi*(e-1)+nbPhi),i) 
         endif

!     PASSAGE DES NOEUDS ASSOCIES DANS SOL
         indNodFace(:,i) = MD%Var(ID)%numbr(W(1:nbPhi))
      enddo

      err = OK()
      return
      end subroutine getMeshFluxTable
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshTagFace(MD, TagFace, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      integer,dimension(:,:),pointer,intent(out):: TagFace
      integer, intent(out)                      :: err 
      
!VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(TagFace)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshDirCndTag')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      TagFace => MD%TagFace

      err = OK()
      return
      end subroutine getMeshTagFace 
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isMeshVarDisc(MD, VarName, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      character(len=*), intent(in)                    :: VarName
      integer, intent(out)                            :: err 

! VARIABLES
      integer                                         :: ID

!VERIFICATION
      if(.not. MD%INITIALIZED)then
         isMeshVarDisc = .false.
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshCtrlPtEl')
         return 
      endif

! DONNER LA VALEUR DE DISC POUR LA VARIABLE VAR
      ID         = getVarID(VarName,err) 
      isMeshVarDisc = MD%Var(ID)%disc

      err = OK()
      return
      end function isMeshVarDisc
!======================================================================!
!                                                                      !
!======================================================================!                                                                    !
      end module MeshMod
