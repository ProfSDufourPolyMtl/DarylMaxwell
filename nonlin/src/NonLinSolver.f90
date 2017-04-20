!======================================================================!
! SOLVEUR NON LINEAIRE ET PROGRESSION TEMPORELLE
! Roland Rivard, Maxime Tousignant, Steven Dufour, Frederic Sirois
! Juillet 2016
!======================================================================!
#include "../../rules.inc"
      module NonLinSolverMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use IOStreamMod
      use BlasAddonsMod
      use ElementMod
!       use FittingMod
      use LinearSolverMod
      use MatrixMod
      use MeshMod
      use QuadratureMod
      use TimeSchemeMod
      use TransformMod
      use UserDefineMod
      use ServiceFunctionMod
#ifdef MAXWELL_
      use MX3DEquationsMod
      use MX3DPhysicsMod
      use MX3DDataIOMod
#endif
#ifdef NAVIER_STOKES_
      use NS3DEquationsMod
      use NS3DPhysicsMod
      use NS3DDataIOMod
#endif
      
      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! CONSTANTES/VARIABLES                                                 !
!======================================================================!
      double precision, parameter, private      :: DIVTOL       = 1.0d20
      integer, parameter, private               :: CONVERGENCE  = 100
      integer, parameter, private               :: DIVERGENCE   = 101
      integer, parameter, private               :: GOON         = 102
      integer, parameter, private               :: STATIONARY   = 100

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!   
      type :: NLSData
      private   
! EQUATIONS A RESOUDRE PAR LE SOLVEUR ELEMENTS FINIS
      character(len=8)                          :: equation    = ''
      
! NOYAUX (TRONC COMMUN)
      type(ElementData), pointer                :: ED          => NULL()
      type(MeshData), pointer                   :: MD          => NULL()
      type(QuadratureData), pointer             :: QD          => NULL()
      type(TimeSchemeData), pointer             :: TSD         => NULL()   
 
! EQUATION DE NAVIER-STOKES
#ifdef NAVIER_STOKES_
      type(NSEData), pointer                    :: NSE         => NULL()
      type(NSPhysicsData), pointer              :: NSPD        => NULL()
#endif      
! EQUATIONS DE MAXWELL
#ifdef MAXWELL_
      type(MXEData), pointer                    :: MXE         => NULL()
      type(MXPhysicsData), pointer              :: MXPD        => NULL()
      type(MXHistoryData), pointer              :: MXHD        => NULL()
      logical                                :: writeHistory   = .false.
#endif      

! DONNEES DU PROBLEME
! DONNEES POUR L'INTEGRATION TEMPORELLE
      double precision                          :: time        = 0.0d0
      double precision                          :: EndTime     = 0.0d0
      double precision                          :: dt          = 0.0d0
      logical                                   :: unsteady    = .false.
      integer                                   :: timeStep    = 0
      integer                                   :: maxTimeStep = 0
      
! DONNEES DU SOLVER
      logical                                   :: buildMat    = .false.
      logical                                   :: diff        = .false.
      
! DONNEES POUR LA RESOLUTION 
! LINEAIRE
      logical                                   :: krylov      = .false.
      logical                                   :: pkrylov     = .false.
      character(len=16)                         :: solver      = ''
      logical                                   :: LPrecond    = .false.
      character(len=8)                          :: LPType      = ''
      logical                                   :: RPrecond    = .false.
      character(len=8)                          :: RPType      =''
      integer                                   :: Maxfil      = 0
      integer                                   :: ProjDim     = 0
      double precision                          :: aTol        = 0.0d0
      double precision                          :: rTol        = 0.0d0
      double precision                          :: maxTol      = 0.0d0
      logical                                   :: isDG        = .false.
      logical                                   :: isSL        = .false.
      double precision                          :: DGResNRMP   = 0.0d0
      double precision                          :: DGdSNRMP    = 0.0d0
      double precision                          :: DGdSNRMINF  = 0.0d0

! NON-LINEAIRE
      logical                                   :: relax       = .true.
      integer                                   :: maxPicard   = 0
      integer                                   :: maxNewton   = 0
      double precision                          :: SolTol      = 0.0d0
      double precision                          :: resTol      = 0.0d0
      
! SYSTEME GLOBAL
      integer                                   :: nbUnknown   = 0
      integer                                   :: nbDGUnknown = 0
      type(Matrix)                              :: AMat
      type(Matrix)                              :: PMat
      
      integer                                   :: nbDOF       = 0
      double precision                          :: SOLCj       = 1.0d0
      type(DoublePointer),dimension(:),pointer  :: SOL         => NULL()
      double precision, dimension(:), pointer   :: t           => NULL()
      double precision, dimension(:), pointer   :: SOLk        => NULL()
      double precision, dimension(:), pointer   :: dSOLdt      => NULL()
      double precision, dimension(:), pointer   :: dSOL        => NULL()
      double precision, dimension(:), pointer   :: RHS         => NULL()

      double precision, dimension(:), pointer   :: y0          => NULL()
      double precision, dimension(:), pointer   :: yp0         => NULL()

! REORDONNEMENT DES INDICES
      logical                                   :: reordering  = .false. 
      integer, dimension(:), pointer            :: PERM        => NULL()
      character(len=8)                          :: ALGO        = ''
      
! GESTION DE L'INITIALISATION
      logical                                   :: INITIALIZED = .false.
      
! TEST 
      logical                                   :: WithRestart = .false.
      logical                                   :: WRMS        = .false.
      double precision                          :: dtRtol      = 1.0d-3
      double precision                          :: dtAtol      = 1.0d-3
      
      end type NLSData

!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
      private                                   :: NLSAssembly
      private                                   :: StatusOfConvergence
      private                                   :: NLSNonLinearSolve
      private                                   :: NLSRelaxation
      private                                   :: NLSSolveUnsteady
      private                                   :: NLSSolutionInitialize
      private                                   :: NLSSolutionUpdate
      private                                   :: NLSTimeStepInitialize
      private                                   :: NLSTimeStepUpdate
      private                                   :: NLSWriteSolution

      contains
      
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!


!======================================================================!
!                                                                      !
!======================================================================!     
      subroutine NLSInitialize(NLS, err)
      implicit none 
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err
      
! VARIABLES COMMUNES
      character(len=8)                          :: equation
      character(len=16)                         :: elType
      character(len=32)                         :: problem
      character(len=32)                         :: buffer
      logical                                   :: thermic
      logical                                   :: unsteady
      character(len=16)                         :: solver
      logical                                   :: krylov
      logical                                   :: pkrylov
      logical                                   :: LPrecond
      character(len=8)                          :: LPType
      logical                                   :: RPrecond
      character(len=8)                          :: RPType
      logical                                   :: Reordering
      integer                                   :: Maxfil
      double precision                          :: atol
      double precision                          :: rtol
      double precision                          :: maxTol
      integer                                   :: maxPicard
      integer                                   :: maxNewton
      double precision                          :: SolTol
      double precision                          :: resTol
      double precision                          :: du
      integer                                   :: precdeg
      logical                                   :: adapt
      logical                                   :: WithRestart
      integer                                   :: order
      double precision                          :: dt
      double precision                          :: ratio0
      double precision                          :: dtRtol
      double precision                          :: dtAtol
      integer                                   :: maxTimeStep
      character(len=8)                          :: TimeScheme
      integer                                   :: ProjDim
      character(len=8)                          :: cdum
      integer                                   :: i
      integer                                   :: idum
      double precision                          :: ti, tf

! VARIABLES NAVIER-STOKES   
#ifdef NAVIER_STOKES_
      integer                                   :: NSLEVEL
      double precision                          :: NSeps
      double precision                          :: NSFDIFFTOL
      double precision                          :: NSepsP
      double precision                          :: NSepsL
      logical                                   :: NSGravity
      logical                                   :: NSCentrifugal
      logical                                   :: NSCoriolis
      logical                                   :: NSSurfTens
      logical                                   :: NSViscDiss
      double precision                          :: NSgamma
      character(len=8)                          :: NSRecType
      character(len=16), dimension(2)           :: NSviscType 
      double precision, dimension(2)            :: NSmu         
      double precision, dimension(2)            :: NSeta         
      double precision, dimension(2)            :: NSCYm         
      double precision, dimension(2)            :: NSlambda      
      double precision, dimension(2)            :: NSCYn        
      logical                                   :: NSLES
      character(len=16)                         :: NSEddyType 
      double precision                          :: NSCs          
      double precision                          :: NSdelta      
      double precision                          :: NSPrt
      double precision, dimension(2)            :: NSrho
      double precision, dimension(2)            :: NSCv
      double precision, dimension(2)            :: NSCk
      double precision, dimension(16)           :: NSAdimCoeff
      logical                                   :: NSUstabilize
      character(len=8)                          :: NSUstabType
      logical                                   :: NSTstabilize
      character(len=8)                          :: NSTstabType
      logical                                   :: NSFstabilize
      character(len=8)                          :: NSFstabType
      logical                                   :: NSPstabilize
      character(len=8)                          :: NSPstabType      
      logical                                   :: NSmultiPhase
      logical, dimension(12)                    :: NSOptVar  
      logical                                   :: NSTrDG
      logical                                   :: isNSTrSL
      character(len=8)                          :: NSTrSLType
      logical                                   :: NSviscoelastic 
      character(len=16)                         :: NSvisModel
      character(len=16)                         :: NSvisForm
      logical                                   :: isNSVisSL
      character(len=8)                          :: NSVisSLType 
      integer                                   :: nbUnknowni  
      integer                                   :: nbDOFi
#endif
      
! VARIABLES MAXWELL  
#ifdef MAXWELL_
      logical                                   :: MXmixed
      logical                                   :: MXregularized
      double precision                          :: MXeps
      logical, dimension(12)                    :: MXOptVar
      integer                                   :: nbMaterial
      integer                                   :: nbElement
      integer                                   :: nbQuad3D 
#endif      
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''

      from = 'NLSInitialize'
      
! VERIFICATION 
      if(NLS%INITIALIZED)then
         err = FAILURE()
         message = 'module deja initialise'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      write(IOS_STDOUT,*)
      write(IOS_STDOUT,*)
      write(IOS_STDOUT,*)
      write(IOS_STDOUT,'(a)')
     &   ' ___________________________________________________________ '
      write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
      write(IOS_STDOUT,'(a)') 
     &   '|                INITIALISATION DU SOLVEUR                  |'
      write(IOS_STDOUT,'(a)')
     &   '|___________________________________________________________|'
      write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
      write(IOS_STDOUT,'(a)') 
     &   "| Lecture du fichier data                                   |"
     
! ON VA VOIR DE QUELLES EQUATIONS IL S'AGIT
      open(unit=IOS_DATA, file=trim(IOS_DATAFILE), action='read')
      rewind(IOS_DATA)
      read(IOS_DATA,*) NLS%equation
      rewind(IOS_DATA)
      close(IOS_DATA)
      
! ACQUISITION DES DONNEES DU PROBLEME A RESOUDRE
      select case(trim(NLS%equation))

! NAVIER STOKES --------------------------------------------------------  
#ifdef NAVIER_STOKES_
      case('NSE')
         call NSReadDataFile
     &   (
     &   elType, problem, thermic, unsteady, NSmultiPhase, NSLEVEL, 
     &   NSeps, NSFDIFFTOL, NSepsP, NSepsL, NSGravity, NSCentrifugal, 
     &   NSCoriolis, NSSurfTens, NSViscDiss, NSgamma, NSRecType, 
     &   NSviscType, NSmu, NSeta, NSCYm, NSlambda, NSCYn, NSLES, 
     &   NSEddyType, NSCs, NSdelta, NSPrt, NSrho, NSCv, NSCk, 
     &   NSAdimCoeff, NSUstabilize, NSUstabType, NSTstabilize, 
     &   NSTstabType, NSFstabilize, NSFstabType, NSPstabilize, 
     &   NSPstabType, krylov, pkrylov, solver, LPrecond, LPType, 
     &   RPrecond, RPType, Reordering, Maxfil, atol, rtol, maxTol, 
     &   maxPicard, maxNewton, SolTol, resTol, du, precdeg, TimeScheme, 
     &   order, adapt, WithRestart, dt, ratio0, dtRtol, dtAtol, 
     &   maxTimeStep, NSOptVar, NSTrDG, isNSTrSL, NSTrSLType, 
     &   NSviscoelastic, NSvisModel, NSvisForm, isNSVisSL, NSVisSLType, 
     &   err
     &   )
! ALLOCATION ET INITIALISATION DES MODULES
         write(IOS_STDOUT,'(a)') 
     &   "| Initialisation des modules internes                       |"
           
! MODULE DE LA PHYSIQUE
         write(IOS_STDOUT,'(a)') 
     &   "|    - Proprietes physiques                                 |"
     
         allocate(NLS%NSPD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
     
         call NSPhysicsInitialize
     &   (
     &   NLS%NSPD, NSviscType, NSmu, NSeta, NSCYm, NSlambda, NSCYn, 
     &   NSrho, NSCv, NSCk, err
     &   )
         if(err /= 0) stop   
 
! ACQUISITION DE DONNEES PROVENANT DE DIFFERENTS MODULES
! MODULE DE QUADRATURE
         write(IOS_STDOUT,'(a)') 
     &   "|    - Integration en espace                                |"
     
         allocate(NLS%QD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
         
         call QuadratureInitialize(NLS%QD, precdeg, err)
         if(err /= 0) stop
         
! MODULE ELEMENT 
         write(IOS_STDOUT,'(a)') 
     &   "|    - Element de reference                                 |"
         allocate(NLS%ED, stat=err)
         
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif

         call ElementInitialize
     &   (
     &   NLS%ED, elType, NLS%equation, .false., thermic, NSmultiphase, 
     &   NSviscoelastic, NSTrDG, err
     &   )
         if(err /= 0) stop

! MODULE DE MAILLAGE
         write(IOS_STDOUT,'(a)') 
     &   "|    - Maillage                                             |"
     
         allocate(NLS%MD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
         if(NSTrDG .or. NSviscoelastic) NLS%isDG = .true.
         if(isNSTrSL .or. isNSVisSL) NLS%isSL = .true.

         call meshInitialize(NLS%MD, NLS%ED, NLS%QD, NLS%isDG, err)
         if(err /= 0) stop

! MODULE DE LA DYNAMIQUE DES FLUIDES    
         write(IOS_STDOUT,'(a)') 
     &   "|    - Dynamique des fluides                                |" 
      
         allocate(NLS%NSE, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif

         call NSEInitialize
     &   (
     &   NLS%NSE, NLS%MD, NLS%ED, NLS%NSPD, NLS%QD, problem, 
     &   thermic, NSmultiPhase, NSLEVEL, NSeps, NSFDIFFTOL, NSepsP, 
     &   NSepsL, NSGravity, NSCentrifugal,NSCoriolis, NSSurfTens, 
     &   NSViscDiss, NSgamma, NSRecType, NSviscType, NSmu, NSeta,NSCYm, 
     &   NSlambda, NSCYn, NSLES, NSEddyType, NSCs, NSdelta, NSPrt, 
     &   NSrho, NSCv, NSCk, NSAdimCoeff, NSUstabilize, NSUstabType, 
     &   NSTstabilize, NSTstabType, NSFstabilize, NSFstabType, 
     &   NSPstabilize, NSPstabType, du, precdeg, unsteady, NSOptVar, 
     &   ProjDim, NSTrDG, isNSTrSL, NSTrSLType, NSviscoelastic,
     &   isNSVisSL, NSVisSLType, err
     &   )
         if(err /= 0) stop
         
! MODULE D'INTEGRATION EN TEMPS
         write(IOS_STDOUT,'(a)') 
     &   "|    - Integration en temps                                 |"
     
         allocate(NLS%TSD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
      
          
         idum = getMeshNbDOF(NLS%MD, err)
         call TimeSchemeInitialize
     &   (
     &   NLS%TSD, TimeScheme, order, adapt, WithRestart, dt, ratio0,  
     &   dtRtol, dtAtol, idum, err
     &   )          
         if(err /= 0) stop  
#endif


! MAXWELL --------------------------------------------------------------  
#ifdef MAXWELL_
      case('MXE')    

         call MXReadDataFile
     &   (
     &   equation, elType, problem, thermic, unsteady, MXmixed, 
     &   MXregularized, MXeps, solver, krylov, pkrylov, LPrecond,  
     &   LPType, RPrecond, RPType, Reordering, Maxfil, atol, rtol,
     &   maxTol, maxPicard, maxNewton, SolTol, resTol, du, precdeg,
     &   TimeScheme, order, adapt, WithRestart, dt, ratio0, dtRtol,
     &   dtAtol, maxTimeStep, MXOptVar, err
     &   )
     
         if(err /= 0)then 
            err = FAILURE()
            message = 'Erreur de lecture du fichier *.data.'
            call WriteErrMessage(err, from, message)
            return
         endif           
      
! ALLOCATION ET INITIALISATION DES MODULES
         write(IOS_STDOUT,'(a)') 
     &   "| Initialisation des modules internes                       |" 
 
! ACQUISITION DE DONNEES PROVENANT DE DIFFERENTS MODULES
! MODULE DE QUADRATURE
         write(IOS_STDOUT,'(a)') 
     &   "|    - Integration en espace                                |"
     
         allocate(NLS%QD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
      
         call QuadratureInitialize(NLS%QD, precdeg, err)
         if(err /= 0) stop
         nbQuad3D = getQuadNbPoint(NLS%QD, 3, err)
      
! MODULE ELEMENT 
         write(IOS_STDOUT,'(a)') 
     &   "|    - Element de reference                                 |"
         allocate(NLS%ED, stat=err)
      
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif

         call ElementInitialize
     &   (
     &   NLS%ED,elType,equation,MXmixed,thermic,.false.,.false.,
     &   .false., err
     &   )
         if(err /= 0) stop
      
! MODULE DE MAILLAGE
         write(IOS_STDOUT,'(a)') 
     &   "|    - Maillage                                             |"
     
         allocate(NLS%MD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif

         call meshInitialize(NLS%MD, NLS%ED, NLS%QD, .false., err)
         if(err /= 0) stop
         nbElement = getMeshNbElement(NLS%MD,err)
         nbMaterial = getMeshNbElTag(NLS%MD,err)
      
! MODULE D'HISTORIQUE
         write(IOS_STDOUT,'(a)') 
     &   "|    - Historique                                           |"
     
         allocate(NLS%MXHD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage( err, from, message )
            return
         endif
          
         call MXHistoryInitialize( NLS%MXHD, nbMaterial, nbElement,
     &      nbQuad3D, err )
         if(err /= 0) stop

! MODULE DE LA PHYSIQUE
         write(IOS_STDOUT,'(a)') 
     &   "|    - Proprietes physiques                                 |"
     
         allocate(NLS%MXPD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
         
         call MXPhysicsInitialize( NLS%MXPD, NLS%MXHD, nbMaterial, err )
         if(err /= 0) stop

! MODULE D'INTEGRATION EN TEMPS
         write(IOS_STDOUT,'(a)') 
     &   "|    - Integration en temps                                 |"
     
         allocate(NLS%TSD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
      
         idum = getMeshNbDOF(NLS%MD, err)         
         call TimeSchemeInitialize( NLS%TSD, TimeScheme, order, adapt,
     &      WithRestart, dt, ratio0, dtRtol, dtAtol, idum, err )
   ! ASSOCIATION DES POINTEURS POUR LES PREDICTIONS         
         if(err==0)then
            call associateTSDPredict( NLS%TSD, NLS%y0, NLS%yp0, err)
         endif
         if(err /= 0) stop

! MODULE D'ELECTRO-MAGNETISME 
         write(IOS_STDOUT,'(a)') 
     &   "|    - Electro-magnetisme                                   |" 
      
         allocate(NLS%MXE, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif

         call MXEInitialize( NLS%MXE, NLS%MD, NLS%ED, NLS%MXPD,
     &      NLS%QD, NLS%MXHD, problem, du, precdeg, unsteady, adapt,
     &      MXmixed, MXregularized, MXeps, MXOptVar, ProjDim, err )
         if(err /= 0) stop

#endif         
      end select
     
! COPIE DES DONNES 
      NLS%unsteady       = unsteady
      NLS%solver         = solver
      NLS%krylov         = krylov
      NLS%pkrylov        = pkrylov
      NLS%LPrecond       = LPrecond
      NLS%LPType         = LPType
      NLS%RPrecond       = RPrecond
      NLS%RPType         = RPType
      NLS%Reordering     = Reordering
      NLS%Maxfil         = Maxfil
      NLS%atol           = atol
      NLS%rtol           = rtol
      NLS%maxTol         = maxTol
      NLS%maxPicard      = maxPicard
      NLS%maxNewton      = maxNewton
      NLS%SolTol         = SolTol
      NLS%resTol         = resTol
      NLS%EndTime        = maxTimeStep*dt
      NLS%maxTimeStep    = maxTimeStep + 1
      NLS%ProjDim        = 0
      NLS%time           = 0.0d0  
      NLS%dtRtol         = dtRtol
      NLS%dtAtol         = dtAtol
      
! CORRECTIONS 
      NLS%WRMS = (trim(NLS%equation)=='MXE') .and. adapt .and. unsteady 
      NLS%WithRestart = NLS%WRMS
      if(adapt .and. unsteady) NLS%maxTimeStep = 1000000000
      if(NLS%pkrylov)          NLS%ProjDim     = ProjDim

! ALLOCATION DES COMPOSANTES DU SYSTEME LINEAIRE GLOBAL    
      NLS%nbDOF     = getMeshNbDOF(NLS%MD, err)
      NLS%nbUnknown = getMeshVarNbUnknown(NLS%MD,'', err)

! ON EN ALLOUE PLUS QUE NECESSAIRE, MAIS CA SIMPLIFIE LA GESTION.
      if(err==0) allocate(NLS%t(MAXNBSOL), stat=err)
      if(err==0) allocate(NLS%SOL(MAXNBSOL),stat=err)
      do i = 1, MAXNBSOL
         if(err == 0) allocate(NLS%SOL(i)%DP(NLS%nbDOF), stat=err)
      enddo
      if(err == 0) allocate(NLS%SOLk(NLS%nbDOF), stat=err)
      if(err == 0) allocate(NLS%dSOLdt(NLS%nbDOF), stat=err)
      if(err == 0) allocate(NLS%dSOL(NLS%nbDOF), stat=err)   
      if(err == 0) allocate(NLS%RHS(NLS%nbUnknown), stat=err)
      if(err == 0) allocate(NLS%PERM(NLS%nbUnknown), stat=err)
      
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! REDUCTION DE LA LARGEUR DE BANDE 
      do i = 1, NLS%nbUnknown 
         NLS%PERM(i)  = i
      enddo  
      NLS%INITIALIZED  =.true.  
      
! ECRITUDE DE LA PARTIE STATIQUE DE LA SORTIE GENERIQUE DE DARYL   
      write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture de la table des coordonnees                 |'
      call WriteCoord(NLS%MD,'./sol/iter',err)

      write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture de la table de connectivite                 |'      
      call WriteConnect(NLS%MD,'./sol/iter',err)
 
      write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture des variables                               |'
      call WriteVariable(NLS%MD,'./sol/iter',err)        
      
      write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture du fichier Daryl.log                        |'    
! ECRIRE LES DONNEES ET LES STATS DANS LE FICHIER DARYL.LOG
      select case(trim(NLS%equation))
#ifdef NAVIER_STOKES_
      case('NSE')
         call NSWriteDataLog
     &   (
     &   NLS%MD, elType, problem, thermic, unsteady, NSmultiPhase, 
     &   NSLEVEL, NSeps, NSFDIFFTOL, NSepsP, NSepsL, NSGravity, 
     &   NSCentrifugal, NSCoriolis, NSSurfTens, NSViscDiss, NSgamma, 
     &   NSRecType, NSviscType, NSmu, NSeta, NSCYm, NSlambda, NSCYn, 
     &   NSLES, NSEddyType, NSCs, NSdelta, NSPrt, NSrho, NSCv, NSCk, 
     &   NSAdimCoeff, NSUstabilize, NSUstabType, NSTstabilize, 
     &   NSTstabType, NSFstabilize, NSFstabType, NSPstabilize, 
     &   NSPstabType, krylov, pkrylov, solver, LPrecond, LPType, 
     &   RPrecond, RPType, Reordering, Maxfil, atol, rtol, maxTol, 
     &   maxPicard, maxNewton, SolTol, resTol, du, precdeg, TimeScheme,
     &   order, adapt, WithRestart, dt, ratio0, dtRtol, dtAtol,  
     &   maxTimeStep, NSOptVar, err
     &   )
#endif
#ifdef MAXWELL_
      case('MXE')
         call MXWriteDataLog
     &   (
     &   NLS%MD, equation, elType, problem, thermic, unsteady, MXmixed, 
     &   MXregularized, MXeps, solver, krylov, pkrylov, LPrecond, 
     &   LPType, RPrecond, RPType, Reordering, Maxfil, atol, rtol,  
     &   maxTol, maxPicard, maxNewton, SolTol, resTol, du, precdeg, 
     &   TimeScheme, order, adapt, WithRestart, dt, ratio0, dtRtol, 
     &   dtAtol, maxTimeStep, MXOptVar, err
     &   )
#endif
      end select
     
      write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
      write(IOS_STDOUT,'(a)') 
     &   '|___________________________________________________________|'

      err = OK()
      return
      end subroutine NLSInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isNLSInitialized(NLS)
      implicit none 
! ARGUMENT
      type(NLSData), intent(in)                 :: NLS
      
      isNLSInitialized = NLS%INITIALIZED
      return 
      end function isNLSInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSFinalize(NLS, err)
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 
      
! VARIABLES 
      integer                                   :: i 
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION 
      from    = 'NLSFinalize'
      message = ''
      
! APPEL DES DESTRUCTEURS DES MODULES
      select case(trim(NLS%equation))
#ifdef NAVIER_STOKES_
      case('NSE')
         call NSEFinalize(NLS%NSE,err)
         call NSPhysicsFinalize(NLS%NSPD,err)
#endif       
#ifdef MAXWELL_
      case('MXE')
         call MXEFinalize(NLS%MXE,err)
         call MXPhysicsFinalize(NLS%MXPD,err)
         call MXHistoryFinalize(NLS%MXHD,err)
#endif               
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return         
      end select
      
      call QuadratureFinalize(NLS%QD,err)
      call TimeSchemeFinalize(NLS%TSD,err)
      call MeshFinalize(NLS%MD,err)
      call ElementFinalize(NLS%ED,err)

! DESALLOCATION LOCALE
      if(associated(NLS%QD))        deallocate(NLS%QD)
      if(associated(NLS%TSD))       deallocate(NLS%TSD)
#ifdef MAXWELL_
      if(associated(NLS%MXE))       deallocate(NLS%MXE)
      if(associated(NLS%MXPD))      deallocate(NLS%MXPD)
      if(associated(NLS%MXHD))      deallocate(NLS%MXHD)
#endif
#ifdef NAVIER_STOKES_      
      if(associated(NLS%NSE))       deallocate(NLS%NSE)
      if(associated(NLS%NSPD))      deallocate(NLS%NSPD)
#endif
      if(associated(NLS%MD))        deallocate(NLS%MD)
      if(associated(NLS%ED))        deallocate(NLS%ED)
      if(associated(NLS%SOLk))      deallocate(NLS%SOLk)
      if(associated(NLS%dSOLdt))    deallocate(NLS%dSOLdt)
      if(associated(NLS%dSOL))      deallocate(NLS%dSOL)
      if(associated(NLS%RHS))       deallocate(NLS%RHS)
      if(associated(NLS%PERM))      deallocate(NLS%PERM)
      
      
      nullify(NLS%QD)
      nullify(NLS%TSD)
#ifdef NAVIER_STOKES_
      nullify(NLS%NSE)
      nullify(NLS%NSPD)
#endif
#ifdef MAXWELL_
      nullify(NLS%MXE)
      nullify(NLS%MXPD)
      nullify(NLS%MXHD)
#endif
      nullify(NLS%MD)
      nullify(NLS%ED)
      nullify(NLS%SOLk)
      nullify(NLS%dSOLdt)
      nullify(NLS%dSOL)
      nullify(NLS%RHS)
      nullify(NLS%PERM)
      
      do i = 1, MAXNBSOL
         deallocate(NLS%SOL(i)%DP)
         nullify(NLS%SOL(i)%DP)
      enddo
      deallocate(NLS%SOL)
      deallocate(NLS%t)
      nullify(NLS%SOL)
      nullify(NLS%t)

      nullify(NLS%y0)
      nullify(NLS%yp0)

      call delMat(NLS%AMat,err)
      call delMat(NLS%PMat,err)
      
      NLS%INITIALIZED = .false.
      
      err = OK()
      return
      end subroutine NLSFinalize     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSAssembly(NLS,err)
      implicit none 
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSAssembly'
      message = ''

! CALCUL DE LA DERIVEE
      if(NLS%unsteady) call TimeSchemeDiff
     &   (
     &   NLS%TSD, NLS%SOL, NLS%dSOLdt, NLS%SOLCj, err
     &   )
      
! AIGUILLAGE 
      select case(trim(NLS%equation))
#ifdef NAVIER_STOKES_
      case('NSE')
         call NSEAssembly
     &   (
     &   NLS%NSE, NLS%time, NLS%SOL(1)%DP, NLS%dSOLdt, NLS%SOLCj,
     &   NLS%pkrylov, NLS%diff, NLS%buildMat, NLS%PERM, NLS%AMat,  
     &   NLS%PMat, NLS%dSOL, NLS%RHS, NLS%DGResNRMP, NLS%DGdSNRMP, 
     &   NLS%DGdSNRMINF, err
     &   )      
#endif    
#ifdef MAXWELL_
      case('MXE')
         call MXEAssembly
     &   (
     &   NLS%MXE, NLS%time, NLS%SOL(1)%DP, NLS%dSOLdt, NLS%SOLCj,
     &   NLS%pkrylov, NLS%diff, NLS%buildMat, NLS%PERM, NLS%AMat,  
     &   NLS%PMat, NLS%dSOL, NLS%RHS, err
     &   )
#endif
      case default
         err = INVALID_ARG_ERR()
         message = 'Option d''assemblage inexistante'
         call WriteErrMessage(err, from, message)
         return
         
      end select
         
      err = OK()
      return
      end subroutine NLSAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSSolve(NLS, err)
      implicit none 
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err

! VARIABLE(S)
      double precision                          :: ti
      double precision                          :: tf
      integer                                   :: MatDim
      character(len=8)                          :: cdum

! VERIFICATION
      if(.not. NLS%INITIALIZED ) then
         err = FAILURE()
         call WriteErrMessage(err,'NLSSolve')
         return
      endif

! LANMXEENT DE LA SIMULATION
      write(IOS_STDOUT,'(a)')
     &   ' ___________________________________________________________ '
      write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
      write(IOS_STDOUT,'(a)') 
     &   '|                        RESOLUTION                         |'
      write(IOS_STDOUT,'(a)')
     &   '|___________________________________________________________|'
     
     
! INITIALISATION
!       write(IOS_STDOUT,'(a)') 
!      &   "  -Solution initiale"
      call NLSSolutionInitialize(NLS,err)

! REDUCTION DE LA LARGEUR DE BANDE
      if(NLS%reordering)then              
!          write(IOS_STDOUT,'(a)') 
!      &   "  -Reordonnement des indices"
! OPTION DE RENUMEROTATION A LA COMPILATION
#ifdef HSL_
         NLS%ALGO = 'SLOAN'
!          NLS%ALGO = 'RCM'
#else
         NLS%ALGO = 'METIS'
#endif

         cdum = 'DCRS'
         if(trim(NLS%ALGO) /= 'METIS') cdum = 'DCCS'
         
! ALLOCATION DES MATRICES TEMPORAIRES
         if(NLS%pkrylov) then
            MatDim = NLS%nbUnknown - NLS%ProjDim
            if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

            MatDim = NLS%nbUnknown
            if(err==0) call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)
         else
            MatDim = NLS%nbUnknown
            if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
         endif
         
! IL FAUT MALHEUREUSEMENT ASSEMBLER 2 FOIS...         
         call NLSAssembly(NLS, err)         
     
! RENUMEROTATION
         call cpu_time(time=ti)
         call ReduceBandwidth(NLS%AMat, NLS%ALGO, NLS%PERM, err)
         call cpu_time(time=tf)
         if(IOS_STATISTICS)then 
            call runtime('Reordonnement des indices', ti, tf)
         endif
         if(err /= 0) then 
            err = FAILURE()
            call WriteErrMessage(err,'NLSSolve')
            return
         endif

! DESALLOCATION
         call delMat(NLS%AMat, err)
         call delMat(NLS%PMat, err)
      endif

      cdum = 'DCRS'
      if(trim(NLS%solver)=='UMF') cdum = 'DCCS'
      if(NLS%pkrylov) then
        MatDim = NLS%nbUnknown - NLS%ProjDim
        if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

        MatDim = NLS%nbUnknown
        if(err==0) call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)
      else
        MatDim = NLS%nbUnknown
        if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
      endif

! RESOLUTION
      if(NLS%timeStep == 0) then 
         call NLSWriteSolution(NLS, './sol/iter', err)
         NLS%timeStep = 1
      else
         NLS%time = getTime(NLS%TSD,err) - getTimeStep(NLS%TSD,err)
         call NLSWriteSolution(NLS, './sol/iter_rst', err)
         NLS%timeStep = NLS%timeStep + 1
      endif
      NLS%time     = getTime(NLS%TSD,err)

      if(NLS%unsteady) then
         call NLSSolveUnsteady(NLS, err)
         if(err /= OK()) return

      else
         write(IOS_STDOUT,*)

         call cpu_time(time=ti)
         call NLSNonLinearSolve(NLS, err)
         call cpu_time(time=tf)
         if(IOS_STATISTICS) 
     &   call runtime('Resolution  non-lineaire', ti, tf)

         if( err == CONVERGENCE .or. err == STATIONARY) then
            call NLSWriteSolution(NLS, './sol/iter', err)

         else
            call NLSWriteSolution(NLS, './sol/error', err)
            err = FAILURE()
            call WriteErrMessage(err,'NLSSolve')
            return
         endif

         write(IOS_STDOUT,*)
      endif 

      err = OK()
      return
      end subroutine NLSSolve;
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSSolveUnsteady(NLS, err)
      implicit none 
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err

! VARIABLES
      double precision                          :: ti, tf
      double precision                          :: dt
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
      DOUBLE PRECISION, DIMENSION(6)            :: XI,YI,W
      INTEGER                                   :: I, J, N
      double precision                          :: en
      double precision                          :: yn
      double precision                          :: time
      logical                                   :: restart
      logical                                   :: NewtonFailure   

      from = 'NLSNLSSolveUnsteady'
      message = ''
      
! INITIALISATION
      time = getTime(NLS%TSD, err)
      
! BOUCLE TRANSITOIRE
      do while (err == OK() .and. NLS%timeStep <= NLS%maxTimeStep .and. 
     &          time <=  NLS%EndTime + 1.0d-4*getTimeStep(NLS%TSD, err))

         write(IOS_STDOUT,*)
         write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)')
     &   '============================================================='
         write(IOS_STDOUT,'(a,i0)')
     &      'PAS DE TEMPS :  ', NLS%timeStep
         write(IOS_STDOUT,'(a,e11.4)')
     &      'TEMPS        : ', time
         write(IOS_STDOUT,'(a)') 
     &   '============================================================='
! RESOLUTION 
         call cpu_time(time=ti)
         call NLSNonLinearSolve( NLS, err )
         call cpu_time(time=tf)
         if(IOS_STATISTICS) 
     &      call runtime('Resolution  non-lineaire', ti, tf)

! GESTION DE L'HISTORIQUE
         call NLSHistory( NLS, NLS%timeStep, err )    

! SOLUTION CONVERGEE
         if(err == CONVERGENCE)then

! ECRITURE DE LA SOLUTION
            call NLSWriteSolution( NLS, './sol/iter', err )
               
! APPEL DE LA MISE A JOUR 
            NewtonFailure = .false.
            call NLSTimeStepUpdate( NLS, restart, NewtonFailure, err )

! COPIE OU REINITIALISATION DE LA SOLUTION
            if(.not. restart)then 
               NLS%timeStep = NLS%timeStep + 1
               time         = getTime(NLS%TSD, err)
               call DCOPY(NLS%nbDOF,NLS%SOL(1)%DP,1,NLS%SOL(2)%DP,1)
            else
               call DCOPY(NLS%nbDOF,NLS%SOL(2)%DP,1,NLS%SOL(1)%DP,1)
            endif

            err = OK()

! SI ON A ATTEINT L'ETAT STATIONNAIRE
         elseif(err == STATIONARY)then
            if(NLS%timeStep > 1)then 
               write(IOS_STDOUT,'(a)')
     &         "Etat stationnaire atteint, fin des iterations."
            endif
            call NLSWriteSolution(NLS, './sol/iter', err)
            err = OK()
            return
            
! SOLUTION NON CONVERGEE
         elseif(NLS%WithRestart)then 
! APPEL DE LA MISE A JOUR 
            NewtonFailure = .true.
            call NLSTimeStepUpdate( NLS, restart, NewtonFailure, err )

! REINITIALISATION DE LA SOLUTION 
            call DCOPY(NLS%nbDOF,NLS%SOL(2)%DP,1,NLS%SOL(1)%DP,1)
         
         else
! ECRITURE DE LA SOLUTION ERRONEE
            call NLSWriteSolution( NLS, './sol/error', err )            
            err = FAILURE()
            call WriteErrMessage( err,'NLSSolveUnsteady' )
            return
         endif 
      enddo

! GESTION DE L'HISTORIQUE
      call NLSHistory( NLS, NLS%timeStep, err )

      return
      end subroutine NLSSolveUnsteady
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSNonLinearSolve(NLS, err)
      implicit none 
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: iterNb
      integer                                   :: failedIterNb
      integer                                   :: SOC 

      logical                                   :: reassemble
      double precision                          :: SNRMP
      double precision                          :: dSNRMP
      double precision                          :: dSNRMWRMS
      double precision                          :: dSNRMINF 
      double precision                          :: errRel
      double precision                          :: ResNRMP
      double precision                          :: Res0NRMP
      double precision                          :: resRel
      double precision                          :: ti
      double precision                          :: tf
      double precision                          :: alpha
      integer                                   :: m
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      integer                                   :: a
      
      double precision, parameter               :: P = 2.0d0
! FONCTION(S)
      double precision                          :: DNRM2
      external                                  :: DNRM2

! INITIALISATION
1000  format
     &  (
     &  'iter     ||duk||      ||duk||/||uk||  ||RHS||      ||duk||inf'
     &  )
1002  format
     &  (
     &  'iter     ||duk||      ||duk||/||uk||  ||RHS||      ||duk||WRMS'
     &  )
1001  format(i0,t8,e12.4,1x,e12.4,4x,e12.4,1x,e12.4)

      from    = 'NLSNonLinearSolve'
      message = ''

!======================================================================!
!                          INITIALISATION                              !
!======================================================================!
      write(IOS_STDOUT,'(a)') 'Initialisation'
      write(IOS_STDOUT,'(a)') '--------------'

      iterNb       = 0
      NLS%buildMat = .true.

      if(NLS%maxPicard > 0) then 
         NLS%diff = .false.
      else
         NLS%diff = .true.
      endif

! ASSEMBLAGE INITIAL
      call cpu_time(time=ti)
      NLS%dSOL = 0.0d0
      call NLSAssembly(NLS, err)
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, from, 'Assemblage')
         return
      endif
      call cpu_time(time=tf)
      if(IOS_STATISTICS) call runtime('Assemblage', ti, tf)
      
! INITIALISATION DES POIDS
      do a = 1, NLS%nbUnknown
         SNRMP = ABS(NLS%SOL(1)%DP(a))
         NLS%SOL(3)%DP(a) = NLS%dtRtol*(SNRMP) + NLS%dtAtol
         NLS%SOL(3)%DP(a) = 1.0d0/NLS%SOL(3)%DP(a)
      enddo      

! CALCUL DES ERREURS ABSOLUES ET RELATIVE INITIALES 
      dSNRMP   = 0.0d0
      dSNRMINF = 0.0d0
      dSNRMWRMS= 1.0d0
      ResNRMP  = DNRMP(NLS%nbUnknown, NLS%RHS, P)
      if(NLS%isDG)then
         ResNRMP       = (NLS%DGResNRMP**P+ResNRMP**P)**(1.0D0/P)
         NLS%DGResNRMP = 0.0d0        
         dSNRMP        = (NLS%DGdSNRMP**P+dSNRMP**P)**(1.0D0/P)
         if(dSNRMINF<NLS%DGdSNRMINF) dSNRMINF = NLS%DGdSNRMINF
      endif

      Res0NRMP = ResNRMP
      SNRMP    = DNRMP(NLS%nbUnknown, NLS%SOL(1)%DP, P)

      resRel = ResNRMP
      if(Res0NRMP > 1.0d-12) resRel = resRel/Res0NRMP

      errRel = dSNRMP
      if(SNRMP > 1.0d-12) errRel = dSNRMP/SNRMP
         
      if(.not. NLS%WRMS)then  
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
         write(IOS_STDOUT,1000)
         write(IOS_STDOUT,1001) iterNb,dSNRMP,errRel,ResNRMP,dSNRMINF
         
         SOC = StatusOfConvergence
     &  (
     &   NLS, SNRMP, dSNRMP, dSNRMINF, ResNRMP+1.0d0, Res0NRMP, iterNb, 
     &   NLS%maxPicard + NLS%maxNewton
     &  )
     
      else         
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
         write(IOS_STDOUT,1002)
         write(IOS_STDOUT,1001) iterNb,dSNRMP,errRel,ResNRMP,dSNRMWRMS
         
         SOC = StatusOfConvergence
     &  (
     &   NLS, 0.0d0, dSNRMWRMS, dSNRMINF, ResNRMP, 0.0d0, iterNb, 
     &   NLS%maxPicard + NLS%maxNewton
     &  )
      endif

      if(SOC == CONVERGENCE)then
         err = STATIONARY
         return
      elseif(SOC /= GOON) then
         err = DIVERGENCE
         return
      endif
!======================================================================!
!                          BOUCLE DE PICARD                            !
!======================================================================!
      if(NLS%maxPicard > 0) then
         write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)') 'Iterations de Picard'
         write(IOS_STDOUT,'(a)') '--------------------'
         if(.not. NLS%WRMS)then 
            write(IOS_STDOUT,1000)
         else
            write(IOS_STDOUT,1002)
         endif

         do while(SOC == GOON .and. iterNb < NLS%maxPicard)
! RESOLUTION DU SYSTEME GLOBAL
            call cpu_time(time=ti)
            
            NLS%dSOL = 0.0d0
            call LinSolve
     &      (
     &      NLS%AMat, NLS%PMat, NLS%dSOL, NLS%RHS, NLS%aTol,
     &      NLS%maxTol, NLS%LPrecond, NLS%LPType, NLS%RPrecond, 
     &      NLS%RPType, NLS%Maxfil, NLS%solver, NLS%pkrylov, 
     &      NLS%krylov, err
     &      )

            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, from, 'linsolve')
               return
            endif

            call cpu_time(time=tf)
            if(IOS_STATISTICS) 
     &      call runtime('Resolution lineaire', ti, tf)

! A LA DERNIERE ITERATION PREPARE LA BOUCLE DE NEWTON SI NECESSAIRE
            if(iterNb == NLS%maxPicard -1 .and. NLS%maxNewton > 0) then 
               NLS%diff = .true.
            endif 

! CALCUL DU FACTEUR DE RELAXATION OPTIMAL ET MISE A JOUR DE LA SOLUTION
            call NLSSolutionUpdate( NLS, resNRMP, P, failedIterNb,
     &                              alpha, reassemble, err )

! ASSEMBLAGE SI PAS DEJA FAIT
            if( reassemble )then
               call cpu_time(time=ti)
               call NLSAssembly(NLS, err)
               if(err /= OK())then
                  err = FAILURE()
                  call WriteErrMessage(err, from, 'Assemblage')
                  return
               endif
               call cpu_time(time=tf)
               if(IOS_STATISTICS) call runtime('Assemblage', ti, tf)
            endif

! CALCUL DES ERREURS ABSOLUES ET RELATIVE          
            dSNRMP   = DNRMP(NLS%nbDOF, NLS%dSOL, P)
            dSNRMINF = DNRMINF(NLS%nbDOF, NLS%dSOL)
            dSNRMWRMS= WRMSNRM(NLS%nbUnknown,NLS%dSol,NLS%SOL(3)%DP)
            SNRMP    = DNRMP(NLS%nbUnknown, NLS%SOL(1)%DP, P)
            ResNRMP  = DNRMP(NLS%nbUnknown, NLS%RHS, P)
            if(NLS%isDG)then
               ResNRMP = (NLS%DGResNRMP**P+ResNRMP**P)**(1.0D0/P)
               dSNRMP  = (NLS%DGdSNRMP**P+dSNRMP**P)**(1.0D0/P)
               
               if(dSNRMINF<NLS%DGdSNRMINF) dSNRMINF = NLS%DGdSNRMINF
               NLS%DGResNRMP   = 0.0d0
               NLS%DGdSNRMP    = 0.0d0
               NLS%DGdSNRMINF  = 0.0d0
            endif
         
            resRel = ResNRMP
            if(Res0NRMP > 1.0d-12) resRel = resRel/Res0NRMP

            errRel = dSNRMP
            if(SNRMP > 1.0d-12) errRel = dSNRMP/SNRMP
            
            iterNb = iterNb + 1
               
            if(.not. NLS%WRMS)then    
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
               write(IOS_STDOUT,1001) 
     &         iterNb,dSNRMP,errRel,ResNRMP,dSNRMINF
         
               SOC = StatusOfConvergence
     &         (
     &         NLS, SNRMP, dSNRMP, dSNRMINF, ResNRMP, Res0NRMP, iterNb, 
     &         NLS%maxPicard
     &         )
            else
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
               write(IOS_STDOUT,1001)
     &         iterNb,dSNRMP,errRel,ResNRMP,dSNRMWRMS
               
               SOC = StatusOfConvergence
     &         (
     &         NLS, 0.0d0, dSNRMWRMS, dSNRMINF, ResNRMP, 0.0d0, iterNb, 
     &         NLS%maxPicard
     &         )
            endif
         enddo  
         
! VERIFICATION DE L'ETAT DE CONVERGENCE
         if(SOC == CONVERGENCE)then
            err = CONVERGENCE
            return
         elseif(SOC /= GOON) then
            err = DIVERGENCE
            return
         endif
      endif
!======================================================================!
!                          BOUCLE DE NEWTON                            !
!======================================================================!
      if(NLS%maxNewton > 0) then
         failedIterNb   = 0
         iterNb         = 0
         NLS%diff       = .true.
         NLS%buildMat   = .true.

         write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)') 'Iterations de Newton'
         write(IOS_STDOUT,'(a)') '--------------------'
         if(.not. NLS%WRMS)then 
            write(IOS_STDOUT,1000)
         else
            write(IOS_STDOUT,1002)
         endif

         do while(SOC == GOON .and. failedIterNb < NLS%maxNewton)
! RESOLUTION DU SYSTEME GLOBAL
            call cpu_time(time=ti)         
            NLS%dSOL = 0.0d0
            call LinSolve
     &        (
     &        NLS%AMat, NLS%PMat, NLS%dSOL, NLS%RHS, NLS%aTol,
     &        NLS%maxTol, NLS%LPrecond, NLS%LPType, NLS%RPrecond, 
     &        NLS%RPType, NLS%Maxfil, NLS%solver, NLS%pkrylov, 
     &        NLS%krylov, err
     &        )
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, from, 'linsolve')
               return
            endif

            call cpu_time(time=tf)
            if(IOS_STATISTICS) 
     &      call runtime('Resolution lineaire', ti, tf)

! CALCUL DU FACTEUR DE RELAXATION OPTIMAL ET MISE A JOUR DE LA SOLUTION
            call NLSSolutionUpdate( NLS, resNRMP, P, failedIterNb,
     &                              alpha, reassemble, err )

! ASSEMBLAGE SI PAS DEJA FAIT
            if( reassemble )then
               call cpu_time(time=ti)
               call NLSAssembly(NLS, err)
               if(err /= OK())then
                  err = FAILURE()
                  call WriteErrMessage(err, from, 'Assemblage')
                  return
               endif
               call cpu_time(time=tf)
               if(IOS_STATISTICS) call runtime('Assemblage', ti, tf)
            endif
            
! CALCUL DES ERREURS ABSOLUES ET RELATIVE
            dSNRMP   = DNRMP(NLS%nbDOF, NLS%dSOL, P)
            dSNRMINF = DNRMINF(NLS%nbUnknown, NLS%dSOL)
            dSNRMWRMS= WRMSNRM(NLS%nbUnknown,NLS%dSol,NLS%SOL(3)%DP)
            SNRMP    = DNRMP(NLS%nbUnknown, NLS%SOL(1)%DP, P)
            ResNRMP  = DNRMP(NLS%nbUnknown, NLS%RHS, P)
            if(NLS%isDG)then
               ResNRMP = (NLS%DGResNRMP**P+ResNRMP**P)**(1.0D0/P)
               dSNRMP  = (NLS%DGdSNRMP**P+dSNRMP**P)**(1.0D0/P)
               
               if(dSNRMINF<NLS%DGdSNRMINF) dSNRMINF = NLS%DGdSNRMINF
               NLS%DGResNRMP   = 0.0d0
               NLS%DGdSNRMP    = 0.0d0
               NLS%DGdSNRMINF  = 0.0d0
            endif
            
            resRel = ResNRMP
            if(Res0NRMP > 1.0d-12) resRel = resRel/Res0NRMP

            errRel = dSNRMP
            if(SNRMP > 1.0d-12) errRel = dSNRMP/SNRMP
            
            iterNb = iterNb + 1
               
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
            if(.not. NLS%WRMS)then
               write(IOS_STDOUT,1001) 
     &         iterNb,dSNRMP,errRel,ResNRMP,dSNRMINF
         
               SOC = StatusOfConvergence
     &         (
     &         NLS, SNRMP, dSNRMP, dSNRMINF, ResNRMP, Res0NRMP, 
     &         failedIterNb, NLS%maxNewton
     &         )            
            else
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
               write(IOS_STDOUT,1001)
     &         iterNb,dSNRMP,errRel,ResNRMP,dSNRMWRMS
               
               SOC = StatusOfConvergence
     &         (
     &         NLS, 0.0d0, dSNRMWRMS, dSNRMINF, ResNRMP, 0.0d0,
     &         failedIterNb, NLS%maxNewton
     &         )
            endif
         enddo

! VERIFICATION DE L'ETAT DE CONVERGENCE
         if(SOC == CONVERGENCE)then
            err = CONVERGENCE
            return
         elseif(SOC /= GOON) then
            err = DIVERGENCE
            return
         endif
      endif

      write(IOS_STDOUT,'(a)')
     &   '============================================================='
      write(IOS_STDOUT,'(a)') 
     &   "               MAXIMUM D'ITERATIONS ATTEINT :-O              "
      write(IOS_STDOUT,'(a)')
     &   '============================================================='

      err = DIVERGENCE
      return
      end subroutine NLSNonLinearSolve
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSSolutionInitialize(NLS,err)
      implicit none
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 

! VARIABLES
      integer                                   :: i
      double precision                          :: dt
      logical                                   :: redemarrage
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSSolutionInitialize'
      message = ''
      
! AIGUILLAGE 
      dt = getTimeStep(NLS%TSD,err)
      select case(trim(NLS%equation))
#ifdef NAVIER_STOKES_
      case('NSE')
         call NSESolutionInitialize
     &   (
     &   NLS%NSE, NLS%maxTimeStep, NLS%timeStep, NLS%t, dt, NLS%SOL, 
     &   redemarrage, err
     &   )
#endif   
#ifdef MAXWELL_
      case('MXE')
         call MXESolutionInitialize
     &   (
     &   NLS%MXE, NLS%maxTimeStep, NLS%timeStep, NLS%t, dt, NLS%SOL, 
     &   redemarrage, err
     &   )    
#endif         
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de solution initiale inexistante'
         call WriteErrMessage(err, from, message)
         return
         
      end select

      if( redemarrage )then 
         call setTimeStep(NLS%TSD, dt, err)
      elseif( NLS%unsteady )then
         call NLSTimeStepInitialize(NLS, err)
      endif 
      
      call TimeSchemeSetup(NLS%TSD,NLS%SOL,NLS%t,err)
      NLS%time = getTime(NLS%TSD,err)
               
      if(err /= 0) return
      err = OK()

      return
      end subroutine NLSSolutionInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSSolutionUpdate( NLS, resNRMPk, P, failedIterNb,
     &                              alpha, reassemble, err )
      implicit none
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      double precision, intent(in)              :: ResNRMPk
      double precision, intent(in)              :: P
      integer, intent(inout)                    :: failedIterNb
      double precision, intent(out)             :: alpha
      logical, intent(out)                      :: reassemble
      integer, intent(out)                      :: err

! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSSolutionUpdate'
      message = ''

! CALCUL DU FACTEUR DE RELAXATION OPTIMAL ET MISE A JOUR DE LA SOLUTION
      if( NLS%relax )then
         call NLSRelaxation( NLS, resNRMPk, P, failedIterNb,
     &                       alpha, reassemble, err )
      else
         failedIterNb = failedIterNb + 1 
         alpha = 1.0d0
         reassemble = .true.
         call DAPERMXPY( NLS%nbUnknown, alpha, NLS%PERM, NLS%dSOL,
     &      NLS%SOL(1)%DP )
         err = OK()
      endif
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, from, 'Relaxation')
         return
      endif
      
! AIGUILLAGE 
      select case(trim(NLS%equation))
#ifdef NAVIER_STOKES_
       case('NSE')
         call NSESolutionUpdate(NLS%NSE, NLS%SOL(1)%DP, err)
         if(err /= 0) return
#endif   
#ifdef MAXWELL_
      case('MXE')
         call MXESolutionUpdate(NLS%MXE, NLS%SOL(1)%DP, err)
         if(err /= 0) return
#endif        
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de solution initiale inexistante'
         call WriteErrMessage(err, from, message)
         return
         
      end select
         
      err = OK()
      return
      end subroutine NLSSolutionUpdate 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSRelaxation( NLS, resNRMPk, P, failedIterNb,
     &                          alpha, reassemble, err )
      implicit none
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      double precision, intent(in)              :: ResNRMPk
      double precision, intent(in)              :: P
      integer, intent(inout)                    :: failedIterNb
      double precision, intent(out)             :: alpha
      logical, intent(out)                      :: reassemble
      integer, intent(out)                      :: err

! VARIABLE(S)
      logical                                   :: buildMat
      logical                                   :: diff
      logical                                   :: cond
      integer                                   :: i
      integer, parameter                        :: nbIterMax   = 10
      double precision, dimension(0:nbIterMax)  :: resNRMPkp1
      double precision                          :: ti, tf

! GESTION D'ERREURS
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSRelaxation'
      message = ''      

! ITERATION INITIALE -------------------------------------------------
      i = 0
      alpha = 1.0d0

   ! COPIE DE SOL_k
      call DCOPY(NLS%nbDOF,NLS%SOL(1)%DP,1,NLS%SOLk,1)

   ! MISE A JOUR DE LA SOLUTION
      call DAPERMXPY2( NLS%nbUnknown, alpha, NLS%PERM, NLS%dSOL,
     &     NLS%SOLk, NLS%SOL(1)%DP )

   ! CALCUL DU RESIDU AVEC ASSEMBLAGE
   ! NOTE: ON ASSEMBLE AU COMPLET AU CAS OU CA PASSE DU PREMIER COUP
      call cpu_time(time=ti)
      call NLSAssembly(NLS, err)
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, from, 'Assemblage')
         return
      endif
      call cpu_time(time=tf)
      if(IOS_STATISTICS) call runtime('Assemblage', ti, tf)
      resNRMPkp1(0) = DNRMP( NLS%nbUnknown, NLS%RHS, P )

   ! VERIFICATION DE LA CONDITION D'ARRET
      if( resNRMPkp1(0)<=0.5d0*resNRMPk )then
         reassemble = .false.
         return
      endif


! ITERATION SUPPLEMENTAIRES (ALGORITHME DE FUJIWARA 1993 MODIFIE) ----
! NOTES : A CHAQUE ITERATION, ON DIVISE LE FACTEUR DE RELAXATION PAR LE
!         NOMBRE D'OR. ON ARRETE SI LE RESIDU AUGMENTE.

   ! ON SAUVEGARDE LES DONNEES ACTUELLES POUR RESTITUTION
      buildMat = NLS%buildMat
      diff     = NLS%diff
      
   ! PARAMETRES POUR L'ASSEMBLAGE
      NLS%buildMat = .false.
      NLS%diff     = .false.
      reassemble   = .true.

      cond = .true.
      do while( cond )

   ! MISE A JOUR DU FACTEUR DE RELAXATION
         i = i+1
         alpha = alpha/CST_GR

   ! MISE A JOUR DE LA SOLUTION
         call DAPERMXPY2( NLS%nbUnknown, alpha, NLS%PERM, NLS%dSOL,
     &      NLS%SOLk, NLS%SOL(1)%DP )

   ! CALCUL DU RESIDU
         call NLSAssembly(NLS, err)
         if(err /= OK())then
            err = FAILURE()
            call WriteErrMessage(err, from, 'Assemblage')
            return
         endif
         resNRMPkp1(i) = DNRMP( NLS%nbUnknown, NLS%RHS, P )

   ! VERIFICATION DE LA CONDITION
         if( resNRMPkp1(i)<=0.5d0*resNRMPk )then
            cond = .false.

      ! RETOUR AU FACTEUR DE RELAXATION PRECEDENT
         elseif( resNRMPkp1(i)>resNRMPkp1(i-1) .and.
     &           resNRMPkp1(i-1)<resNRMPk )then
            alpha = alpha*CST_GR
            call DAPERMXPY2( NLS%nbUnknown, alpha, NLS%PERM, NLS%dSOL,
     &         NLS%SOLk, NLS%SOL(1)%DP )
            cond = .false.

   ! ECHEC DE L'AMELIORATION DE LA SOLUTION
   ! NOTE : ON MET ALPHA A 0.1 AFIN D'ESSAYER DE SORTIR D'UN MINIMUM LOCAL
         elseif( i==nbIterMax )then
            alpha = 0.1d0
            call DAPERMXPY2( NLS%nbUnknown, alpha, NLS%PERM, NLS%dSOL,
     &         NLS%SOLk, NLS%SOL(1)%DP )
            failedIterNb = failedIterNb + 1
            cond = .false.

         endif

      enddo
      
! RESTITUTION DES DONNEES D'ENTREE
      NLS%buildMat = buildMat
      NLS%diff     = diff

      err = OK()
      return
      end subroutine NLSRelaxation     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSTimeStepInitialize(NLS,err)
      implicit none
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 

! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSTimeStepInitialize'
      message = ''
         
! AIGUILLAGE 
      select case(trim(NLS%equation))
#ifdef NAVIER_STOKES_
      case('NSE')
         call NSETimeStepInitialize
     &   (
     &   NLS%NSE, NLS%SOL, NLS%dSOLdt, NLS%SOLCj, err
     &   )
         if(err /= 0) return
#endif    
#ifdef MAXWELL_
      case('MXE')
         call MXETimeStepInitialize
     &   (
     &   NLS%MXE, NLS%SOL, NLS%dSOLdt, NLS%SOLCj, err
     &   )
         if(err /= 0) return
#endif         
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de mise a jours inexistante'
         call WriteErrMessage(err, from, message)
         return
         
      end select
         
      err = OK()
      return
      end subroutine NLSTimeStepInitialize       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSTimeStepUpdate(NLS,restart,NewtonFailure, err)
      implicit none
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      logical, intent(out)                      :: restart
      logical, intent(in)                       :: NewtonFailure
      integer, intent(out)                      :: err 

! VARIABLES
      character(len=8)                          :: cdum
      integer                                   :: MatDim  
      logical                                   :: reallocMat
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSTimeStepUpdate'
      message = ''

! MISES A JOUR DES SOLUTIONS
! INITIALISATION DE SOL 
      call TimeSchemeUpdate
     &   (
     &   NLS%TSD, NLS%SOL(1)%DP, NLS%time, restart, NewtonFailure, err
     &   )

! CALCUL DES PREDICTIONS DE LA PARTIE IRREVERSIBLE DE B
#ifdef MAXWELL_
      if( trim(NLS%equation)=='MXE' )then
         call MXETimeSchemePredictY( NLS%MXE, NLS%y0, NLS%yp0, err )
      endif
#endif

! ON NE CHANGE RIEN D'AUTRE SI RESTART
      if(restart)then 
         err = OK()
         return
      endif
      
      NLS%time = getTime(NLS%TSD,err)
          
! AIGUILLAGE 
      select case(trim(NLS%equation))
#ifdef NAVIER_STOKES_
      case('NSE')
         call NSETimeStepUpdate
     &   (
     &   NLS%NSE, NLS%time, NLS%SOL, NLS%dSOLdt, reallocMat, err
     &   )

! REALLOCATION DES MATRICES SI NECESSAIRES
         if(reallocMat)then 
            cdum = 'DCRS'
            if(trim(NLS%solver)=='UMF') cdum = 'DCCS'
            if(NLS%pkrylov) then
               call delMat(NLS%AMat,err)
            
               MatDim = NLS%nbUnknown - NLS%ProjDim
               if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

               MatDim = NLS%nbUnknown
               if(NLS%pkrylov)then
                  call delMat(NLS%PMat,err)
                  if(err==0) 
     &            call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)
               endif

            else
               MatDim = NLS%nbUnknown
               call delMat(NLS%AMat,err)
               if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
            endif        
         endif 
         if(err /= 0) return
#endif  
#ifdef MAXWELL_
      case('MXE')
         call MXETimeStepUpdate
     &   (
     &   NLS%MXE, NLS%time, NLS%SOL, NLS%dSOLdt, reallocMat, err
     &   )

! REALLOCATION DES MATRICES SI NECESSAIRES
         if(reallocMat)then 
            cdum = 'DCRS'
            if(trim(NLS%solver)=='UMF') cdum = 'DCCS'
            if(NLS%pkrylov) then
               call delMat(NLS%AMat,err)
            
               MatDim = NLS%nbUnknown - NLS%ProjDim
               if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

               MatDim = NLS%nbUnknown
               if(NLS%pkrylov)then
                  call delMat(NLS%PMat,err)
                  if(err==0) 
     &            call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)
               endif

            else
               MatDim = NLS%nbUnknown
               call delMat(NLS%AMat,err)
               if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
            endif        
         endif 
         if(err /= 0) return
#endif         
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de mise a jours inexistante'
         call WriteErrMessage(err, from, message)
         return         
      end select
         
      err = OK()
      return
      end subroutine NLSTimeStepUpdate         
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine NLSWriteSolution(NLS, filename, err)
      implicit none 
! ARGUMENTS
      type(NLSData)                             :: NLS
      character(len=*), intent(in)              :: filename
      integer, intent(out)                      :: err 
      
! VARIABLES
      double precision                          :: dt

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from    = 'NLSWriteSolution'
      message = ''

! AIGUILLAGE 
      select case(trim(NLS%equation))
#ifdef NAVIER_STOKES_
      case('NSE')
         call NSEWriteSolution
     &   (
     &   NLS%NSE, NLS%TSD, trim(filename), NLS%maxTimeStep, 
     &   NLS%timeStep, NLS%time, NLS%SOL(1)%DP, err
     &   )
         if(err /= 0) return
#endif   
#ifdef MAXWELL_
      case('MXE')
         dt = getTimeStep( NLS%TSD, err )
         call MXEWriteSolution
     &   (
     &   NLS%MXE, trim(filename), NLS%maxTimeStep, 
     &   NLS%timeStep, NLS%time, dt, NLS%SOL(1)%DP, NLS%dSOLdt, 
     &   NLS%SOLCj, err
     &   )
         if(err /= 0) return
#endif         
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de mise a jours inexistante'
         call WriteErrMessage(err, from, message)
         return         
      end select
         
      err = OK()
      return 
      end subroutine NLSWriteSolution
!======================================================================!
! GESTION DE L'HISTORIQUE DU MODELE DE PREISACH                        !
!======================================================================! 
      subroutine NLSHistory( NLS, timeStep, err )
      implicit none 
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(in)                       :: timeStep
      integer, intent(inout)                    :: err 
      
! VARIABLES
      integer                                   :: SOC
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! SATUT DE CONVERGENCE
      SOC = err

! INITIALISATION
      from    = 'NLSHistory'
      message = ''

! AIGUILLAGE 
      select case(trim(NLS%equation))
#ifdef NAVIER_STOKES_
      case('NSE')
         err = SOC
         return
#endif   
#ifdef MAXWELL_
      case('MXE')
         if( useHistory(NLS%MXHD) )then

! MISE A JOUR DE L'HISTORIQUE DE PREISACH
            if( SOC==CONVERGENCE .or. SOC==STATIONARY )then
               NLS%writeHistory = .true.
               call MXEHistoryUpdate( NLS%MXE, NLS%SOL(1)%DP, err )

! ECRITURE DE L'HISTORIQUE DE PREISACH
            elseif( err==DIVERGENCE .or. err==OK() )then
               if( NLS%writeHistory )then
                  call MXEWriteHistory( NLS%MXE, timeStep-1, err )
                  NLS%writeHistory = .false.
               else
                  err = SOC
                  return
               endif
            else
               err = INVALID_ARG_ERR()
               message = 'statut de convergence inattendu'
               call WriteErrMessage( err, from, message )
               return
            endif

            if( err/=0 )then
               message = 'Erreur dans le traitement de l''historique'
               call WriteErrMessage( err, from, message )
               return
            endif

         else
            err = SOC
            return
         endif
#endif         
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de mise a jours inexistante'
         call WriteErrMessage(err, from, message)
         return         
      end select
         
      err = SOC

      return 
      end subroutine NLSHistory
!======================================================================!
!                                                                      !
!======================================================================!    
      integer function StatusOfConvergence
     &  (
     &   NLS, SNRMP, DSNRMP, DSNRMINF, ResNRMP, Res0NRMP, iterNb, 
     &   maxIter
     &  )
      implicit none
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      double precision, intent(in)              :: SNRMP
      double precision, intent(in)              :: DSNRMP
      double precision, intent(in)              :: DSNRMINF
      double precision, intent(in)              :: ResNRMP
      double precision, intent(in)              :: Res0NRMP
      integer, intent(in)                       :: iterNb
      integer, intent(in)                       :: maxIter

! FONCTIONS
      logical                                   :: ISNAN
      double precision                          :: ResTol
      double precision                          :: SolTol
      
! EVALUATION DES TOLERENCES
      ResTol = NLS%ResTol*(Res0NRMP + 1.0d0)
      SolTol = NLS%SolTol*(SNRMP  + 1.0d0)

! VERIFICATION DE L'ETAT DE CONVERGENCE
      if (DSNRMP <= SolTol .and. ResNRMP <= ResTol .and. 
     &   iterNb <= maxIter)then
         write(IOS_STDOUT,'(a)')
     &   '============================================================='
         write(IOS_STDOUT,'(a)') 
     &   '               CONVERGENCE DES ITERATIONS :-)                '
         write(IOS_STDOUT,'(a)')
     &   '============================================================='

         StatusOfConvergence = CONVERGENCE
         return
      endif 

      SolTol = DSNRMP
      if(SNRMP > 1.0d-12) SolTol = SolTol/SNRMP
      
      if( SolTol >= DIVTOL .or. ResNRMP >= DIVTOL .or.
     &    ISNAN(SolTol) .or. ISNAN(ResNRMP)) then
         write(IOS_STDOUT,'(a)')
     &   '============================================================='
         write(IOS_STDOUT,'(a)') 
     &   '               DIVERGENCE DES ITERATIONS :-(                 '
         write(IOS_STDOUT,'(a)')
     &   '============================================================='

         StatusOfConvergence = DIVERGENCE
         return
      endif 

      StatusOfConvergence = GOON
      return 
      end function StatusOfConvergence
!======================================================================!
!                                                                      !
!======================================================================!  
      end module NonLinSolverMod   