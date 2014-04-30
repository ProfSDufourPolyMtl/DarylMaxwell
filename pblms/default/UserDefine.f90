      module UserDefineMod
      use ConstantMod
      implicit none 
!======================================================================!
! LES CONSTANTES                                                       !
!======================================================================!      
      double precision, parameter, private      :: Re    =  1.0d0
      double precision, parameter, private      :: Q     =  0.5d0
      double precision, parameter, private      :: vTop  =  0.0d0  
      double precision, parameter, private      :: UDeps        = 0.2d0    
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
      double precision                          :: dpdx

      dpdx = -12.0d0*(2.0d0*Q -vTop/2.0d0)


! INITIALISATION DES FLAGS
      flag = 0
      ND = 0.0d0

! CORPS DE LA FONCTION

! ENTREE
      if(tag == 33 ) then
         select case(var)
         case('U1')
            ND = 64.0d0*x(2)*(0.25-x(2))
            flag = 1!0

         case('U2')
            ND = 0.0d0
            flag = 0

         case('U3')
            ND = 0.0d0
            flag = 0

         case('F')
!             ND = 2.0d0
            if(x(2) > UDeps) then
               ND =  1.0d0
            elseif(x(2) < -UDeps) then
               ND = 0.0d0
            else
               ND = 0.5d0*x(2)/UDeps + 0.5d0
            endif
            flag = 1

         case('T')
            ND = 1.0d0
            flag = 2
         end select
      endif 
! ENTREE
      if(tag == 35 ) then
         select case(var)
         case('U1')
            ND = -192.0d0*x(2)*(0.25+x(2))
            flag = 1!0

         case('U2')
            ND = 0.0d0
            flag = 0

         case('U3')
            ND = 0.0d0
            flag = 0

         case('F')
!             ND = 2.0d0
            if(x(2) > UDeps) then
               ND = 1.0d0
            elseif(x(2) < -UDeps) then
               ND = 0.0d0
            else
               ND = 0.5d0*x(2)/UDeps + 0.5d0
            endif
            flag = 1

         case('T')
            ND = 0.5d0
            flag = 1
         end select
      endif 

! SORTIE
      if(tag == 38 .or. tag == 40)then
          select case(var)
          case('U1')
             ND = 0.0d0
             flag = 0
 
          case('U2')
             ND = 0.0d0 
             flag = 1
 
          case('U3')
             ND = 0.0d0
             flag = 1
 
          case('T')
             ND = 0.0d0
             flag = 0
          end select
       endif 

! DESSUS/DESSOUS
      if(tag == 11 .or. tag == 23)then
         select case(var)
         case('U1')
            ND = 0.0d0
            flag = 1

           case('U2')
            ND = 0.0d0 
            flag = 1

           case('U3')
            ND = 0.0d0
            flag = 1

           case('F')
            ND = 0.0d0!1.0d0!0.0d0
            flag = 0
         end select
      endif 

! COTES
      if(tag == 31 .or. tag == 27 .or. tag == 19 .or. tag == 15) then
         select case(var)
         case('U1')
            ND = 0.0d0
            flag = 0

         case('U2')
            ND = 0.0d0 
            flag = 0

         case('U3')
            ND = 0.0d0
            flag = 1

         case('T')
            ND = 0.0d0
            flag = 0
         end select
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
      

      return
      end subroutine VectDirichlet     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DDirichlet(var, tag, x, t, flag, VD)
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
      

      return
      end subroutine DDirichlet     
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
      
! CORPS DE LA FONCTION      
      select case(var)
      case('U1')
!          NIS = 1.0d-6
         if(x(2)>=0.0d0)then 
            NIS = 64.0d0*x(2)*(0.25-x(2))!1.0d-6!exp(x(1)+x(2)+x(3))
         elseif(x(2)<0.0d0)then
            NIS =  -192.0d0*x(2)*(0.25+x(2))
         endif
      case('U2')
         NIS = 1.0d-6

      case('U3')
         NIS = 1.0d-6

      case('T')
         NIS = 1.0d-6

      case('F')
!          NIS = 2.0d0
         if(x(2) > UDeps) then
            NIS =  1.0d0
         elseif(x(2) < -UDeps) then
            NIS = 0.0d0
         else
            NIS = 0.5d0*x(2)/UDeps + 0.5d0
         endif
         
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
      VIS = 0.0d0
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

!       if(tag == 4)then
!          flag = 1
!          xT(1) = 0.0d0
!       endif
     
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
! 1) LE DEBIT EST UNE CONSTANTE PAR SURFACE QUI NE PEUT DEPENDRE QUE 
!    DU TEMPS. (LA DEPENDANCE EN TEMPS N'EST PAS IMPLEMENTEE.)
! 2) LADITE SURFACE DOIT ETRE PLANE. DE CE FAIT, ON A QUE LA NORMALE 
!    N EST UN VECTEUR CONSTANT.
! 3) ICI LE FLAG PERMET D'IDENTIFIER LE NUMERO DE L'ENTREE ET LA 
!    PRESENCE D'UNE CONDITION.
!    0 => PAS DE DEBIT IMPOSE SUR CETTE SURFACE.
!    I => UN DEBIT EST IMPOSE SUR CETTE SURFACE ET CELLE-CI APPARTIENT
!         A L'ENTREE I. CETTE ASTUCE PERMET DE GERER LES ENTREES FORMEES
!         DE PLUS D'UNE SURFACE. E.G. UN CERCLE FORME DE 4 QUARTS.

! INITIALISATION DES FLAGS
      flag = 0
      Current = 0.0d0
      N = (/0.0d0, 0.0d0, 0.0d0/)

! CORPS DE LA FONCTION
!       if(tag == 33) then 
!          Current = 0.5d0
!          N = (/1.0d0, 0.0d0, 0.0d0/)
!          flag = 0!1
!       endif  

!       if(tag == 35) then 
!          Current = 1.0d0
!          N = (/1.0d0, 0.0d0, 0.0d0/)
!          flag = 0!2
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
         select case(material)
            case(1)
            PQType     = 'CONSTANT'
            PQParam(1) = 1.0d0
            
         case(2)
            PQType     = 'CONSTANT'
            PQParam(1) = 1.7d-7
         end select
      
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
