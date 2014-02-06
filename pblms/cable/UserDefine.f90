      module UserDefineMod
      use ConstantMod
      implicit none 
      
!======================================================================!
! LES INTERFACES (POLYMORPHISME)                                       !
!======================================================================!
      interface Dirichlet
         module procedure NodalDirichlet, VectDirichlet
      end interface Dirichlet  
      
      interface InitialSolution
         module procedure NodalInitialSolution, VectInitialSolution
      end interface InitialSolution
      
      contains    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NodalDirichlet(var, tag, x, t, flag, ND)
      implicit none 

! ARGUMENT(S)
      character(len=*)                          :: var
      integer                                   :: tag
      double precision, dimension(3)            :: x
      double precision                          :: t
      integer                                   :: flag
      double precision                          :: ND

! VARIABLE(S)


! INITIALISATION DES FLAGS
      flag = 0
      ND   = 0.0d0

! CORPS DE LA FONCTION
! CYLINDRE INTERIEUR
      if(tag==3) then
         select case(var)
         case('H1')
            ND   = -x(2)*0.1d0
            flag = 1
            
         case('H2')
            ND   =  x(1)*0.1
            flag = 1
            
         case('H3')
            ND   = 0.0D0
            flag = 1
           
         end select
      endif 

! DESSUS/DESSOUS
      if(tag==5 .or. tag==6) then
         select case(var)
         case('H1')
            ND   = 0.0D0
            flag = 0 
            
         case('H2')
            ND   =  0.0d0
            flag = 0
            
         case('H3')
            ND   = 0.0D0
            flag = 0
            
         end select
      endif 

! CYLINDRE EXTERIEUR
      if(tag==4) then
         select case(var)
         case('H1')
            ND   = 0.0D0
            flag = 0 
            
         case('H2')
            ND   =  0.0d0
            flag = 0
            
         case('H3')
            ND   = 0.0D0
            flag = 0
  
         end select
      endif 
      
      if(0==0)then
 ! CYLINDRE INTERIEUR
      if(tag==24 .or. tag==28 .or. tag==32 .or. tag==36)then
         select case(var)
         case('H1')
            ND   = -x(2)*0.1d0
            flag = 1
            
         case('H2')
            ND   =  x(1)*0.1
            flag = 1
            
         case('H3')
            ND   = 0.0D0
            flag = 1
            
         end select
      endif 

! DESSUS/DESSOUS
      if(tag==11 .or. tag==53) then
         select case(var)
         case('H1')
            ND   = 0.0d0
            flag = 0 
            
         case('H2')
            ND   = 0.0d0
            flag = 0
            
         case('H3')
            ND   = 0.0D0
            flag = 0
            
         end select
      endif 

! CYLINDRE EXTERIEUR
      if(tag==40 .or. tag==44 .or. tag==48 .or. tag==52) then
         select case(var)
         case('H1')
            ND   = -x(2)/160.0d0
            flag = 0 
            
         case('H2')
            ND   =  x(1)/160.0d0
            flag = 0
            
         case('H3')
            ND   = 0.0D0
            flag = 0
            
         end select
      endif 
      endif

      return
      end subroutine NodalDirichlet
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectDirichlet(var, tag, x, t, flag, VD)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: var
      integer                                   :: tag
      double precision, dimension(3)            :: x
      double precision                          :: t
      integer                                   :: flag
      double precision, dimension(3)            :: VD

! INITIALISATION DES FLAGS
      flag = 0
      VD   = 0.0d0
! CORPS DE LA FONCTION    

      return
      end subroutine VectDirichlet     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NodalInitialSolution(var,x,NIS)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: var
      double precision, dimension(3)            :: x
      double precision                          :: NIS

! VARIABLE(S)
      double precision                          :: R
      
! CORPS DE LA FONCTION      
      R   = x(1)*x(1) + x(2)*x(2) 
      select case(var)
      case('H1')
         NIS = -x(2)*1.0d1/R
         
      case('H2')
         NIS = x(1)*1.0d1/R
         
      case('H3')
         NIS = 0.0D0
         
      case('L')
         NIS = 0.0D0   
         
      case default
         NIS = 0.0d0
      end select

      return
      end subroutine NodalInitialSolution
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInitialSolution(var,x,VIS)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: var
      double precision, dimension(3)            :: x
      double precision, dimension(3)            :: VIS

! VARIABLE(S)
      double precision                          :: R
      
! CORPS DE LA FONCTION
      select case(var)
      case('H')
         VIS = 0.0d0
      case default
         VIS = 0.0d0
      end select
      return
      end subroutine VectInitialSolution       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PeriodicCondition(tag, x, xT, flag)
      implicit none 
! ARGUMENT(S)
      integer                                   :: tag
      double precision, dimension(3)            :: x
      double precision, dimension(3)            :: xT
      integer                                   :: flag

! NOTES:
! 1) FLAG = 0 => AUCUNE CONDITION PERIODIQUE N'EST IMPOSEE SUR LA 
!                FACE NUMETOTEE TAG
! 2) FLAG = 1 => UNE CONDITION PERIODIQUE EST IMPOSEE SUR LA FACE 
!                NUMETOTEE TAG. 
! 3) x EST UN POINT SUR LA SURFACE NUMETOTEE TAG xT DOIT CONTENIR LE 
!    POINT SUIVANT LE LOI DE PERIODICITE.
!    EX. :
!    SUPPOSONS QU'ON VEUILLE IMPOSER UNE CONDITION DE PERIODICITE AUX 
!    SURFACE 1 ET 2, LES EXTREMITES  D'UN CYLINDRE DE HAUTEUR H ORIENTE 
!    SELON Y. DANS CE CAS, SI X1 = (0,0,0) EST UN POINT SUR 1 ET 
!    X2 = (1 ,H,0) EST UN POINT SUR 2, LA FONCTION DOIT RETOURNEE :
!    POUR x=X1 ET TAG = 1, xT = (0,H,0) ET FLAG =1;
! OU
!    POUR x=X2 ET TAG = 2, xT = (1,0,0) ET FLAG =1.
!    
! ATTENTION!
! LES MAILLAGES DES SURFACES PERIODIQUES DOIVENT CORRESPONDRE 
! EXACTEMENT.

! INITIALISATION DES FLAGS
      flag = 0
      xT = x

      if(tag==2 .or. tag==3 .or. tag==4 .or. tag==5 .or. tag==6)then
         flag = 1
         xT(3) = 0.1d0
      endif
     
      return
      end subroutine PeriodicCondition
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function Current(tag, t, N, flag)
      implicit none 
! ARGUMENT(S)
      integer                                   :: tag
      double precision                          :: t
      double precision, dimension(3)            :: N
      integer                                   :: flag

! NOTES:
! 1) LE Current EST UNE CONSTANTE PAR SURFACE QUI NE PEUT DEPENDRE QUE 
!    DU TEMPS. (LA DEPENDANCE EN TEMPS N'EST PAS IMPLEMENTEE.)
! 2) LADITE SURFACE DOIT ETRE PLANE. DE CE FAIT, ON A QUE LA NORMALE 
!    N EST UN VECTEUR CONSTANT.
! 3) ICI LE FLAG PERMET D'IDENTIFIER LE NUMERO DE L'ENTREE ET LA 
!    PRESENCE D'UNE CONDITION.
!    0 => PAS DE Current IMPOSE SUR CETTE SURFACE.
!    I => UN Current EST IMPOSE SUR CETTE SURFACE ET CELLE-CI APPARTIENT
!         A L'ENTREE I. CETTE ASTUCE PERMET DE GERER LES ENTREES FORMEES
!         DE PLUS D'UNE SURFACE. E.G. UN CERCLE FORME DE 4 QUARTS.

! INITIALISATION DES FLAGS
      flag = 0
      Current = 0.0d0
      N = (/0.0d0, 0.0d0, 0.0d0/)

! CORPS DE LA FONCTION
      if(tag == 3) then 
         Current = 1.0d0
         N = (/0.0d0, 0.0d0, 1.0d0/)
         flag = 1
      endif  

!       if(tag == 4) then 
!          Current = 1.0d0
!          N = (/0.0d0, 0.0d0, 1.0d0/)
!          flag = 2
!       endif 
!       
!       if(tag == 5) then 
!          Current = 1.0d0
!          N = (/0.0d0, 0.0d0, 1.0d0/)
!          flag = 3
!       endif  
! 
!       if(tag == 6) then 
!          Current = 1.0d0
!          N = (/0.0d0, 0.0d0, 1.0d0/)
!          flag = 4
!       endif 

      return
      end function Current
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PhysicalQuantity(name, material, PQType, PQParam)
      implicit none 
! ARGUMENT
      character(len=*)                          :: name
      integer                                   :: material
      character(len=*)                          :: PQType
      double precision, dimension(:)            :: PQParam
      
! VARIABLES

! CORPS DE LA FONCTION 
      PQParam = 1.0d0
      PQType  = 'CONSTANT'
      
      select case(trim(name))
      case('MU')
         PQParam = 4.0D-7*CST_PI
         PQType  = 'CONSTANT'
!          select case(material)
!          case(1)
!             PQType     = 'CONSTANT'
!             PQParam(1) = 1.0d0
!             
!          case(2)
!             PQType     = 'CONSTANT'
!             PQParam(1) = 1.0d0
!          end select
         
      case('RHO')
         if(material==5)then
            PQType     = 'CONSTANT'
            PQParam(1) = 1.0d0
         endif
            
         if(material==1 .or. material==2 .or. 
     &      material==3 .or. material==4)then
            PQType     = 'CONSTANT'
            PQParam(1) = 1.7d-7          
         endif
      
      case('EPS')
         select case(material)
            case(1)
            PQType     = 'CONSTANT'
            PQParam(1) = 1.0d0
            
         case(2)
            PQType     = 'CONSTANT'
            PQParam(1) = 1.0d0
         end select
         
      end select
      
      
      end subroutine PhysicalQuantity
!======================================================================!
!                                                                      !
!======================================================================!
      end module UserDefineMod
