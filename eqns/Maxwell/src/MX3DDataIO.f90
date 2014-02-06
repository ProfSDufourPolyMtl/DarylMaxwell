      module MX3DDataIOMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use IOStreamMod
      use ConstantMod
      use ErrorMod
      use ElementMod
      use MeshMod
      use ServiceFunctionMod
      use TimeSchemeMod
      use UserDefineMod
      implicit none
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!


!======================================================================!
! GESTION DES ENTREES SORTIES                                          !
!======================================================================!
      
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                   :: NbOfZeros
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXReadDataFile
     &  (
     &  equation, elType, problem, thermic, unsteady, mixed, 
     &  regularized, rparam, solver, krylov, pkrylov, LPrecond, LPType, 
     &  RPrecond, RPType, Reordering, Maxfil, atol, rtol, maxTol, 
     &  maxPicard, maxNewton, duTol, resTol, du, precdeg, TIMESCHEME, 
     &  order, adapt, WithRestart, dt, ratio0, dtRtol, dtAtol, 
     &  maxTimeStep, OptVar, err
     &  )
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(out)                   :: equation
      character(len=*), intent(out)                   :: elType
      character(len=*), intent(out)                   :: problem
      logical, intent(out)                            :: thermic
      logical, intent(out)                            :: unsteady
      logical, intent(out)                            :: mixed
      logical, intent(out)                            :: regularized
      double precision, intent(out)                   :: rparam
      character(len=*), intent(out)                   :: solver
      logical, intent(out)                            :: krylov
      logical, intent(out)                            :: pkrylov
      logical, intent(out)                            :: LPrecond
      character(len=*), intent(out)                   :: LPType
      logical, intent(out)                            :: RPrecond
      character(len=*), intent(out)                   :: RPType
      logical, intent(out)                            :: Reordering
      integer, intent(out)                            :: Maxfil
      double precision, intent(out)                   :: atol
      double precision, intent(out)                   :: rtol
      double precision, intent(out)                   :: maxTol
      integer, intent(out)                            :: maxPicard
      integer, intent(out)                            :: maxNewton
      double precision, intent(out)                   :: duTol
      double precision, intent(out)                   :: resTol
      double precision, intent(out)                   :: du
      integer, intent(out)                            :: precdeg
      character(len=*), intent(out)                   :: timeScheme
      integer, intent(out)                            :: order
      logical, intent(out)                            :: adapt
      logical, intent(out)                            :: WithRestart
      double precision, intent(out)                   :: dt
      double precision, intent(out)                   :: ratio0
      double precision, intent(out)                   :: dtRtol
      double precision, intent(out)                   :: dtAtol
      integer, intent(out)                            :: maxTimeStep
      logical, dimension(12), intent(out)             :: OptVar
      integer, intent(out)                            :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''

! LECTURE DU FICHIER *.DATA
      open(unit=IOS_DATA, file=IOS_DATAFILE, action='read')
  
      read(IOS_DATA, *) equation
      read(IOS_DATA, *) elType
      read(IOS_DATA, *) problem
      read(IOS_DATA, *) thermic
      read(IOS_DATA, *) unsteady
      read(IOS_DATA, *) mixed
      read(IOS_DATA, *) regularized
      read(IOS_DATA, *) rparam
      read(IOS_DATA, *) solver
      read(IOS_DATA, *) krylov
      read(IOS_DATA, *) pkrylov
      read(IOS_DATA, *) LPrecond
      read(IOS_DATA, *) LPType
      read(IOS_DATA, *) RPrecond
      read(IOS_DATA, *) RPType
      read(IOS_DATA, *) reordering
      read(IOS_DATA, *) Maxfil
      read(IOS_DATA, *) atol
      read(IOS_DATA, *) rtol
      read(IOS_DATA, *) maxTol
      read(IOS_DATA, *) maxPicard
      read(IOS_DATA, *) maxNewton
      read(IOS_DATA, *) duTol
      read(IOS_DATA, *) resTol
      read(IOS_DATA, *) du
      read(IOS_DATA, *) precdeg
      read(IOS_DATA, *) TimeScheme
      read(IOS_DATA, *) order
      read(IOS_DATA, *) adapt
      read(IOS_DATA, *) WithRestart
      read(IOS_DATA, *) dt
      read(IOS_DATA, *) ratio0
      read(IOS_DATA, *) dtRtol
      read(IOS_DATA, *) dtAtol
      read(IOS_DATA, *) maxTimeStep
      read(IOS_DATA, *) OptVar(1)
      read(IOS_DATA, *) OptVar(2)
      read(IOS_DATA, *) OptVar(3)
      read(IOS_DATA, *) OptVar(4)
      read(IOS_DATA, *) OptVar(5)
      read(IOS_DATA, *) OptVar(6)
      read(IOS_DATA, *) OptVar(7)
      read(IOS_DATA, *) OptVar(8)
      read(IOS_DATA, *) OptVar(9)
      read(IOS_DATA, *) OptVar(10)
      read(IOS_DATA, *) OptVar(11)
      read(IOS_DATA, *) OptVar(12)
      
      close(IOS_DATA)
 
! VERIFICATION DES DONNEES, CA ARRETE SAUVAGEMENT LE CODE POUR CERTAINES
! INCOHERENCES DANS LES DONNEES.
      call MXDataCheckOut
     &  (
     &  equation, elType, problem, thermic, unsteady, mixed, 
     &  regularized, rparam, solver, krylov, pkrylov, LPrecond, LPType, 
     &  RPrecond, RPType, Reordering, Maxfil, atol, rtol, maxTol, 
     &  maxPicard, maxNewton, duTol, resTol, du, precdeg, TIMESCHEME, 
     &  order, adapt, WithRestart, dt, ratio0, dtRtol, dtAtol, 
     &  maxTimeStep, err
     &  )
      err = OK()
      return
      end subroutine MXReadDataFile
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXDataCheckOut
     &  (
     &  equation, elType, problem, thermic, unsteady, mixed, 
     &  regularized, rparam, solver, krylov, pkrylov, LPrecond, LPType, 
     &  RPrecond, RPType, Reordering, Maxfil, atol, rtol, maxTol, 
     &  maxPicard, maxNewton, duTol, resTol, du, precdeg, TIMESCHEME, 
     &  order, adapt, WithRestart, dt, ratio0, dtRtol, dtAtol, 
     &  maxTimeStep, err
     &  )
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                    :: equation
      character(len=*), intent(in)                    :: elType
      character(len=*), intent(in)                    :: problem
      logical, intent(in)                             :: thermic
      logical, intent(in)                             :: unsteady
      logical, intent(in)                             :: mixed
      logical, intent(in)                             :: regularized
      double precision, intent(in)                    :: rparam
      character(len=*), intent(in)                    :: solver
      logical, intent(in)                             :: krylov
      logical, intent(in)                             :: pkrylov
      logical, intent(in)                             :: LPrecond
      character(len=*), intent(in)                    :: LPType
      logical, intent(in)                             :: RPrecond
      character(len=*), intent(in)                    :: RPType
      logical, intent(in)                             :: Reordering
      integer, intent(in)                             :: Maxfil
      double precision, intent(in)                    :: atol
      double precision, intent(in)                    :: rtol
      double precision, intent(in)                    :: maxTol
      integer, intent(in)                             :: maxPicard
      integer, intent(in)                             :: maxNewton
      double precision, intent(in)                    :: duTol
      double precision, intent(in)                    :: resTol
      double precision, intent(in)                    :: du
      integer, intent(in)                             :: precdeg
      character(len=*), intent(in)                    :: timeScheme
      integer, intent(in)                             :: order
      logical, intent(in)                             :: adapt
      logical, intent(in)                             :: WithRestart
      double precision, intent(in)                    :: dt
      double precision, intent(in)                    :: ratio0
      double precision, intent(in)                    :: dtRtol
      double precision, intent(in)                    :: dtAtol
      integer, intent(in)                             :: maxTimeStep
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                         :: tag
      logical                                         :: isPeriodic
      logical                                         :: isCurrent
      logical                                         :: isCnd
      double precision, dimension(3)                  :: x
      double precision, dimension(3)                  :: xT
      double precision, dimension(3)                  :: N
      double precision                                :: ddum
      integer                                         :: flag
      
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message      
      
! INITIALISATION 
      from    = 'DataCheckOut'
      message = '' 
      
      isPeriodic = .false.
      isCurrent  = .false.
      isCnd      = .false.
      x          = 0.0d0
      N          = 1.0d0
      flag       = 0
      tag        = 0 
    
! J'AI MIS LES PRINCIPAUX CAS, IL VA SANS DIRE QU'IL FAUDRA CERTAINEMENT
! AJOUTER D'AUTRE TEST.

! VERIFICATION DE LA COHERENCE DES DONNEES 
! CE N'EST PAS PROPRE, MAIS... CA EVITE DE DEMARRER QQC QUI NE 
! FONCTIONNERA PAS. 
      do while(tag < 1000 .and. (.not. isCnd))
         tag = tag + 1
     
         flag = 0
         ddum = Current(tag, 0.0d0, N, flag)
         isCurrent = (flag > 0)
   
         isCnd = isCnd .or. isCurrent
      enddo 
     
      if(isCnd .and. pkrylov)then 
         write(IOS_STDOUT,'(a)') 
         write(IOS_STDOUT,'(a)') 
     & 'Les conditions directionnelles sont incompatibles avec'
         write(IOS_STDOUT,'(a)') 
     & 'les methodes iteratives projetees.'    
         write(IOS_STDOUT,'(a)') 'Too bad!'
         write(IOS_STDOUT,'(a)') 
        stop
      endif
      
      if(trim(elType)=='N1-P1' .and. 
     &   trim(problem) == 'NODAL_EDDY_CURRENT')then 
         write(IOS_STDOUT,'(a)') 
         write(IOS_STDOUT,'(a)') 
     & 'Les elements de Nedelec sont incompatibles avec la formulation'
         write(IOS_STDOUT,'(a)') 
     & 'nodale des equations pour les courant de Foucault.'
         write(IOS_STDOUT,'(a)') 'Too bad!'
         write(IOS_STDOUT,'(a)') 
         stop
      endif
      
      if(.not. trim(elType)=='N1-P1' .and. 
     &   trim(problem) == 'VECT_EDDY_CURRENT')then 
         write(IOS_STDOUT,'(a)') 
         write(IOS_STDOUT,'(a)') 
     & 'Les elements de Lagrange sont incompatibles avec la formulation'
         write(IOS_STDOUT,'(a)') 
     & 'vectorielle des equations pour les courant de Foucault.'
         write(IOS_STDOUT,'(a)') 'Too bad!'
         write(IOS_STDOUT,'(a)') 
         stop
      endif

           
      err = OK()
      return
      end subroutine MXDataCheckOut
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXWriteDataLog
     &  (
     &  MD, equation, elType, problem, thermic, unsteady, mixed, 
     &  regularized, rparam, solver, krylov, pkrylov, LPrecond, LPType, 
     &  RPrecond, RPType, Reordering, Maxfil, atol, rtol, maxTol, 
     &  maxPicard, maxNewton, duTol, resTol, du, precdeg, TIMESCHEME, 
     &  order, adapt, WithRestart, dt, ratio0, dtRtol, dtAtol, 
     &  maxTimeStep, OptVar, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      character(len=*), intent(in)                    :: equation
      character(len=*), intent(in)                    :: elType
      character(len=*), intent(in)                    :: problem
      logical, intent(in)                             :: thermic
      logical, intent(in)                             :: unsteady
      logical, intent(in)                             :: mixed
      logical, intent(in)                             :: regularized
      double precision, intent(in)                    :: rparam
      character(len=*), intent(in)                    :: solver
      logical, intent(in)                             :: krylov
      logical, intent(in)                             :: pkrylov
      logical, intent(in)                             :: LPrecond
      character(len=*), intent(in)                    :: LPType
      logical, intent(in)                             :: RPrecond
      character(len=*), intent(in)                    :: RPType
      logical, intent(in)                             :: Reordering
      integer, intent(in)                             :: Maxfil
      double precision, intent(in)                    :: atol
      double precision, intent(in)                    :: rtol
      double precision, intent(in)                    :: maxTol
      integer, intent(in)                             :: maxPicard
      integer, intent(in)                             :: maxNewton
      double precision, intent(in)                    :: duTol
      double precision, intent(in)                    :: resTol
      double precision, intent(in)                    :: du
      integer, intent(in)                             :: precdeg
      character(len=*), intent(in)                    :: timeScheme
      integer, intent(in)                             :: order
      logical, intent(in)                             :: adapt
      logical, intent(in)                             :: WithRestart
      double precision, intent(in)                    :: dt
      double precision, intent(in)                    :: ratio0
      double precision, intent(in)                    :: dtRtol
      double precision, intent(in)                    :: dtAtol
      integer, intent(in)                             :: maxTimeStep
      logical, dimension(12), intent(in)              :: OptVar
      integer, intent(out)                            :: err

! VARIABLE(S) 
      integer                                   :: nbElement  
      integer                                   :: nbNode           
      integer                                   :: nbUnknown
      integer                                   :: HnbUnknown
      integer                                   :: H1nbUnknown
      integer                                   :: H2nbUnknown
      integer                                   :: H3nbUnknown
      integer                                   :: LnbUnknown
      integer                                   :: QnbUnknown
      integer                                   :: nbDOF
      
      character(len=8)                         :: on_off = ''
      character(len=8), parameter              :: on  = 'OUI'
      character(len=8), parameter              :: off = 'NON'

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE MESH
      nbElement   = getMeshNbElement(MD,err) 
      nbNode      = getMeshNbNode(MD,err) 
      nbUnknown   = getMeshVarNbUnknown(MD,'',err)
      HnbUnknown  = getMeshVarNbUnknown(MD,'H',err)
      H1nbUnknown  = getMeshVarNbUnknown(MD,'H1',err)
      H2nbUnknown  = getMeshVarNbUnknown(MD,'H2',err)
      H3nbUnknown  = getMeshVarNbUnknown(MD,'H3',err)
      LnbUnknown  = getMeshVarNbUnknown(MD,'L',err)
      QnbUnknown  = getMeshVarNbUnknown(MD,'I',err)
      nbDOF       = getMeshNbDOF(MD,err)


! IMPRESSION A L'ECRAN DES DONNEES RECUEILLIES
      open(unit=IOS_LOG, file=IOS_LOGFILE, action='write')
      write(IOS_LOG,'(a)')
     &   ' ___________________________________________________________ '
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      write(IOS_LOG,'(a)') 
     &   '|                   DONNEES DU PROBLEME                     |'
      write(IOS_LOG,'(a)')
     &   '|___________________________________________________________|'
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
      write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Equations                    : ", equation,              "|"

      write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Probleme                     : ", problem,               "|"
 
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type d'element               : ", elType,                "|"
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
      write(IOS_LOG,'(a)') 
     &   "| INTEGRATION EN TEMPS                                      |" 
     
      write(IOS_LOG,'(a)') 
     &   '| --------------------                                      |'
     
      on_off = off
      if(unsteady) on_off = on    
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Mode transitoire             : ", trim(on_off),          "|"
      
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Schema d'integration         : ",trim(timeScheme),       "|"
     
      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Ordre                        : ", order,                 "|"
     
      on_off = off
      if(adapt) on_off = on
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Adaptation                   : ", trim(on_off),          "|"
     
      on_off = off
      if(WithRestart) on_off = on
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Redemarrage                  : ", trim(on_off),          "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Pas de temps (voulu)         : ", dt,                    "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Ratio initial                : ", ratio0,                "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance relative           : ", dtRtol,                "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance absolue            : ", dtAtol,                "|"     

      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Nombre de pas de temps       : ", maxTimeStep,           "|"
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
         
      write(IOS_LOG,'(a)') 
     &   "| OPTIONS DE RESOLUTION                                     |"
     
      write(IOS_LOG,'(a)') 
     &   '| ---------------------                                     |'
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Solveur                      : ", solver,                "|"  

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance absolue            : ", atol ,                 "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance maximale           : ", maxTol,                "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Iterations de Picard         : ", maxPicard,             "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')  
     &   "| Iterations de Newton         : ", maxNewton,             "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance sur ||duk||/||uk|| : ", duTol,                 "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance sur ||RHS||        : ", resTol,                "|"
     
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
      on_off = off
      if(LPrecond) on_off = on    
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Precondisionneur a gauche    : ", trim(on_off),          "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type de preconditionneur     : ", LPType,                "|"
     
      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Maximum d'element par ligne  : ", Maxfil,                "|"   
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      
      on_off = off
      if(RPrecond) on_off = on    
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Precondisionneur a droite    : ", trim(on_off),          "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type de preconditionneur     : ", RPType,                "|"
     
      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Maximum d'element par ligne  : ", Maxfil,                "|"   
         
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'

      write(IOS_LOG,'(a)') 
     &   "| QUELQUES STATISTIQUES                                     |"
     
      write(IOS_LOG,'(a)') 
     &   '| ---------------------                                     |'
      
      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Nombre d'elements            : ", nbElement,             "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Nombre de noeuds total       : ", nbNode,                "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Nombre de degres de liberte  : ", nbDOF,                 "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues           : ", nbUnknown,             "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues H         : ", HnbUnknown,            "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues H1        : ", H1nbUnknown,           "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues H2        : ", H2nbUnknown,           "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues H3        : ", H3nbUnknown,           "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues L         : ", LnbUnknown,            "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues Q         : ", QnbUnknown,            "|"

      write(IOS_LOG,'(a)')
     &   '|___________________________________________________________|'
      write(IOS_LOG,*)
      write(IOS_LOG,*)
      write(IOS_LOG,*)
      
      close(IOS_LOG)

      err = OK()
      return
      end subroutine MXWriteDataLog
!======================================================================!
!                                                                      !
!======================================================================!
      end module MX3DDataIOMod
