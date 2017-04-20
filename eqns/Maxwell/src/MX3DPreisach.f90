!======================================================================!
! MODELE DE PREISACH 3D
! Maxime Tousignant, Steven Dufour, Frederic Sirois
! Juillet 2016
!======================================================================!
      module MX3DPreisachMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use IOStreamMod
      use VectorialInterpolationMod
      use ConstantMod
      implicit none
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!
! NUMERO IDENTIFIANT LE MODELE
      integer, parameter                     :: MX_PREISACH    = 12
! TAILLE MINIMALE DU VECTEUR D'HISTORIQUE
      integer, parameter, private            :: defaultSize    = 8
! NOMBRE MAXIMAL DE POINTS DANS L'HISTORIQUE
      integer, parameter, private            :: maxPrevSize    = 512
! MU0
      double precision, private              :: mu0            = 1.0d0

!======================================================================!
! DONNEES POUR LA QUADRADURE D'INTEGRATION A LA SURFACE D'UNE SPHERE   !
!======================================================================!
!       include 'MX1DLebedevY.lbdv'
! NOTE : PARTIE REVERSIBLE EN Y SEULEMENT EGALEMENT
!       include 'MX3DLebedevO5.lbdv'
      include 'MX3DLebedevO7.lbdv'
!       include 'MX3DLebedevO9.lbdv'
!       include 'MX3DLebedevO11.lbdv'
      
!======================================================================!
! STRUCTURE DE DONNE CONTENANT L'INFORMATION D'UN MATERIAU             !
!======================================================================!
      type, private :: AlphaBeta
   ! PERMEABILITE DE LA PARTIE REVERSIBLE A H=0
      double precision                             :: muMax    = 0.0d0
   ! MAGNETISATION A SATURATION
      double precision                             :: Msat     = 0.0d0
   ! MAGNETISATION A REMANENCE
      double precision                             :: Mrem     = 0.0d0
   ! PARAMETRES DE LA COURBE B-H (forme M+ = tanh((h+c)/b) )
      integer                                      :: n        = 0
      double precision, dimension(3)               :: a, b, c  = 0.0d0
      double precision, dimension(3)               :: sh2cb    = 0.0d0
      double precision, dimension(3)               :: ch1cb    = 0.0d0
      double precision, dimension(3)               :: ch2cb    = 0.0d0
      double precision, dimension(3)               :: Hinf     = 0.0d0
   ! ETAT DE L'INITIALISATION DE LA STRUCTURE DE DONNEE
      logical                                      :: init     = .false.
      end type AlphaBeta
!======================================================================!
! POINTEUR VERS UN TYPE ALPHA-BETA                                     !
!======================================================================!
      type, private :: ABpointer
      type(AlphaBeta), pointer                     :: AB       => NULL()
      end type ABpointer
!======================================================================!
!                                                                      !
!======================================================================!
      type(ABpointer),dimension(:),allocatable     :: ABDomains
      private                                      :: ABDomains
!======================================================================!
! STRUCTURE DE DONNEE CONTENANT L'HISTORIQUE DE PREISACH SCALAIRE      !
!======================================================================!
      type, private :: ScalarPreisach
   ! NOMBRE DE POINTS DANS L'HISTORIQUE (SANS COMPTER (h,h))
      integer                                      :: n         = 0
   ! Alpha_n et Beta_n A LA Kieme ITERATION DE NEWTON
      double precision                             :: lastMax   = 0.0d0
      double precision                             :: lastMin   = 0.0d0
   ! VALEURS PRECEDENTES DES MAX ET MIN DE CHAMP MAG
      double precision,dimension(:),allocatable    :: prevMax
      double precision,dimension(:),allocatable    :: prevMin
   ! VALEUR PRECEDENTE DU CHAMP MAG
      double precision                             :: prevH     = 0.0d0
   ! SENS DE LA VARIATION DU CHAMP
      integer                                      :: var       = 0
   ! FLAG POUR LE CALCUL DE LA MAGNETISATION
      logical                                      :: quickM = .false.
   ! VALEUR DE LA SOMME PARTIELLE DU CALCUL DE LA MAGNETISATION
      double precision                          :: partialSum   = 0.0d0
      end type ScalarPreisach
!======================================================================!
!                                                                      !
!======================================================================!
      type(ScalarPreisach)                         :: SPtemp
      private                                      :: SPtemp
!======================================================================!
! STRUCTURE DE DONNEE CONETANT L'HISTORIQUE DE PREISACH VECTORIEL      !
!======================================================================!
      type :: VectorPreisach
      private
      type(ScalarPreisach),dimension(:),pointer    :: SP       => NULL()
      type(AlphaBeta), pointer                     :: AB       => NULL()
      logical                                      :: init     = .false.
      end type VectorPreisach
!======================================================================!
! FONCTIONS PRIVES                                                     !
!======================================================================!
      private                             :: isAlphaBetaInitialized
      private                             :: isVectorPreisachInitialized

      private                             :: calcM
      private                             :: calcPartialSum
      private                             :: calcDMDH
      private                             :: tempScalarPreisach
      private                             :: dynamicScalarPreisachHist
      private                             :: projNorm

      private                             :: Everett
      private                             :: DaEverett
      private                             :: DbEverett
      private                             :: Mirr
      private                             :: dMirr
      private                             :: d2Mirr
      private                             :: Mrev
      private                             :: dMrev
      private                             :: d2Mrev

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!


!======================================================================!
! INITIALISATION DU DOMAINE ALPHA-BETA                                 !
!======================================================================!
      subroutine InitializeAlphaBeta( material, nbMaterial, PQParam,
     &                                err )
      implicit none
! ARGUMENT
      integer, intent(in)                          :: material
      integer, intent(in)                          :: nbMaterial
      double precision, dimension(:), intent(in)   :: PQParam
      integer, intent(inout)                       :: err
      
! VARIABLES
      type(AlphaBeta), target                      :: AB
      integer                                      :: i, j

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = '' 
      character(len=CST_BUFFLEN)                   :: message  = ''    

! INITIALISATION
      from    = 'InitializeAlphaBeta'

      if( .not. allocated(ABDomains) )then
         allocate( ABDomains(nbMaterial), stat=err )
         if(err/=0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage( err, from, message )
            return
         endif
      endif

      if( .not. allocated(SPtemp%prevMax) )then
         allocate(SPtemp%prevMax(maxPrevSize),stat=err)
         if(err==0) allocate(SPtemp%prevMin(maxPrevSize),stat=err)
         if(err/=0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage( err, from, message )
            return
         endif
      endif

! VERIFICATIONS
      if( associated(ABDomains(material)%AB) )then
         if( isAlphaBetaInitialized(ABDomains(material)%AB) )then
            err = OK()
            return
         endif

! ALLOCATION
      else
         allocate(ABDomains(material)%AB)

      endif

! COPIE DES PARAMETRES DU MATERIAU
   ! PERMEABILITE DU VIDE (VALEUR PRIVEE DU MODULE DE PREISACH) 
      mu0 = PQParam(1)

   ! PARAMETRES DE LA COURBE B-H
      AB%a(1) = PQParam(2)
      AB%b(1) = PQParam(3)
      AB%c(1) = PQParam(4)
      AB%a(2) = PQParam(5)
      AB%b(2) = PQParam(6)
      AB%c(2) = PQParam(7)
      AB%a(3) = PQParam(8)
      AB%b(3) = PQParam(9)
      AB%c(3) = PQParam(10)

   ! DETERMINATION DU NOMBRE DE TANH ACTIVES
      AB%n = 0
      do i = 1, 3
         if( AB%a(i)/=0.0d0 ) AB%n = AB%n + 1
      enddo

      if( AB%n==0 )then
         err = FAILURE()
         message = 'Parametres du modele de Preisach invalides'
         call WriteErrMessage(err, from, message)
         return
      endif

! TRAITEMENT DES PARAMETRES DE LA COURBE B-H

   ! VERIFICATION DES PARAMETRES
      do i = 1, AB%n
         if( AB%b(i)<=0.0d0 .or. AB%c(i)<0.0d0 )then
            err = FAILURE()
            message = 'Parametres du modele de Preisach invalides'
            call WriteErrMessage(err, from, message)
            return
         endif
      enddo

! CALCUL DE muMax, Msat ET Mrem
      AB%muMax = mu0 
      AB%Mrem  = 0.0d0
      AB%Msat  = 0.0d0
      do i = 1, AB%n
         AB%muMax = AB%muMax + dMrev( AB, 0.0d0 ) 
         AB%Mrem  = AB%Mrem + AB%a(i)*tanh(AB%c(i)/AB%b(i))
         AB%Msat  = AB%Msat + AB%a(i)
      enddo

! CALCUL DES CONSTANTES
      do i = 1, AB%n
         AB%sh2cb(i) = sinh(2.0d0*AB%c(i)/AB%b(i))
         AB%ch1cb(i) = cosh(AB%c(i)/AB%b(i))
         AB%ch2cb(i) = cosh(2.0d0*AB%c(i)/AB%b(i))
      enddo

! CALCUL DU CHAMP MAXIMAL POUR EVITER LES ERREURS MACHINES
      do i = 1, AB%n
         AB%Hinf(i) = 0.99d0*AB%b(i)*log(huge(1.0d0))
      enddo

! MISE A JOUR DU STATUT DE L'INITIALISATION
      AB%init = .true.

! COPIE DANS LA STRUCTURE GLOBALE
      ABDomains(material)%AB = AB

      err = OK()
      
      return
      end subroutine InitializeAlphaBeta
!======================================================================!
!                                                                      !
!======================================================================!
      function isAlphaBetaInitialized( AB )
      implicit none
      logical                                :: isAlphaBetaInitialized
! ARGUMENT
      type(AlphaBeta), intent(inout)               :: AB

      isAlphaBetaInitialized = AB%init    

      return
      end function isAlphaBetaInitialized
!======================================================================!
! FINALISATION DU DOMAINE ALPHA-BETA                                   !
!======================================================================!
      subroutine FinalizeAlphaBeta( nbMaterial, err )
      implicit none
! ARGUMENT
      integer, intent(in)                          :: nbMaterial
      integer, intent(out)                         :: err

! VARIABLE
      integer                                      :: material

! VERIFICATION
      if( .not. allocated(ABDomains) )then
         err = OK()
         return
      endif

! DESALLOCATION DE ABDomains
      do material = 1, nbMaterial
         if( associated(ABDomains(material)%AB) )then
            if( isAlphaBetaInitialized(ABDomains(material)%AB) )then
               ABDomains(material)%AB%init = .false.
               deallocate(ABDomains(material)%AB)
               nullify(ABDomains(material)%AB)
            endif
         endif
      enddo
      deallocate(ABDomains)



! DESALLOCATION DE SPtemp
      if( allocated(SPtemp%prevMax) )then
         deallocate(SPtemp%prevMax)
         deallocate(SPtemp%prevMin)
      endif

      err = OK()

      return
      end subroutine FinalizeAlphaBeta
!======================================================================!
! INITIALISATION DE L'HISTORIQUE DE PREISACH VECTORIEL                 !
!======================================================================!
      subroutine InitializeVectorPreisach( VP, material, err )
      implicit none

! ARGUMENTS
      type(VectorPreisach), intent(inout)          :: VP
      integer, intent(in)                          :: material
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: i   

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = '' 
      character(len=CST_BUFFLEN)                   :: message  = ''    

! INITIALISATION
      from    = 'InitializeVectorPreisach'

! VERIFICATION
      if( .not. isAlphaBetaInitialized(ABDomains(material)%AB) )then
         err     = FAILURE()
         message = 'Domaine Alpha-Beta non initialise'
         call WriteErrMessage( err, from, message )
         return 
      endif

! CONNECTION AU DOMAINE ALPHA-BETA APPROPRIE
      VP%AB => ABDomains(material)%AB

! ALLOCATION
      allocate( VP%SP(nbLebQuad), stat=err )
      if(err/=0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage( err, from, message )
         return
      endif

! BOUCLE SUR LES ORIENTATIONS DE LEBEDEV
      do i = 1, nbLebQuad

   ! INITIALISATION DU Ieme MODELE DE PREISACH SCALAIRE
         call InitializeScalarPreisach( VP%AB, VP%SP(i), err )
         if(err/=0) return

      enddo

      VP%init = .true.

      err = OK()
      
      return
      end subroutine InitializeVectorPreisach
!======================================================================!
!                                                                      !
!======================================================================!
      function isVectorPreisachInitialized( VP )
      implicit none
      logical                          :: isVectorPreisachInitialized
! ARGUMENT
      type(VectorPreisach), intent(inout)          :: VP

      isVectorPreisachInitialized = VP%init    

      return
      end function isVectorPreisachInitialized
!======================================================================!
! FINALISATION DU DOMAINE ALPHA-BETA                                   !
!======================================================================!
      subroutine FinalizeVectorPreisach( VP, err )
      implicit none
! ARGUMENT
      type(VectorPreisach), intent(inout)          :: VP
      integer, intent(out)                         :: err

! VARIABLE
      integer                                      :: i

! VERIFICATION
      if( .not. VP%init )then
         err = OK()
         return
      endif

! DESALLOCATION
      do i = 1, nbLebQuad
         deallocate(VP%SP(i)%prevMax)
         deallocate(VP%SP(i)%prevMin)
      enddo
      deallocate(VP%SP)
 
! DISSOCIATION DES POINTEURS
      nullify(VP%SP)
      nullify(VP%AB)

! MISE A JOUR DU STATUT DE L'INITIALISATION
      VP%init = .false.

      err = OK()

      return
      end subroutine FinalizeVectorPreisach
!======================================================================!
! CALCUL DE LA DENSITE DE FLUX MAGNETIQUE                              !
!======================================================================!
      subroutine PreisachB( VP, H, B, err )
      implicit none
! ARGUMENTS

      type(VectorPreisach), intent(inout)          :: VP
      double precision, dimension(3), intent(in)   :: H
      double precision, dimension(3), intent(out)  :: B              
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: i
      double precision                             :: muScal, normH

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''

! INITIALISATION
      from    = 'PreisachB'
      normH   = sqrt(H(1)*H(1) + H(2)*H(2) + H(3)*H(3))

! VERIFICATION
      if( .not. isVectorPreisachInitialized(VP) )then
         message = 'Historique de Vector Preisach non initialise'
         err = FAILURE()
         call WriteErrMessage( err, from, message )
        return
      endif

! EVALUATION DE LA PERMEABILITE REVERSIBLE
      if( normH < epsilon(1.0d0) )then
         muScal = VP%AB%muMax
      else
         muScal = mu0 + Mrev( VP%AB, normH )/normH
      endif

! EVALUATION DE L'INDUCTION
      B(1:3) = muScal*H(1:3)

! ! 1D Y
!       B(1) = 0.0d0
!       B(3) = 0.0d0

      err = OK()

      return
      end subroutine PreisachB
!======================================================================!
! CALCUL DE LA PERMEABILITE DIFFERENTIELLE                             !
!======================================================================!
      subroutine PreisachMu( VP, H, mu, err )
      implicit none
! ARGUMENTS

      type(VectorPreisach), intent(inout)          :: VP
      double precision, dimension(3), intent(in)   :: H
      double precision, dimension(3,3), intent(out):: mu             
      integer, intent(out)                         :: err

! VARIABLES
      double precision, dimension(3,3)             :: dY 
      integer                                      :: i
      double precision                             :: muScal, normH

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''

! INITIALISATION
      from    = 'PreisachMu'
      normH   = sqrt(H(1)*H(1) + H(2)*H(2) + H(3)*H(3))

! VERIFICATION
      if( .not. isVectorPreisachInitialized(VP) )then
         message = 'Historique de Vector Preisach non initialise'
         err = FAILURE()
         call WriteErrMessage( err, from, message )
        return
      endif

! EVALUATION DE LA PERMEABILITE DIFFERENTIELLE REVERSIBLE
      muScal = mu0 + dMrev( VP%AB, normH )

! CONSTRUCTION DU TENSEUR
      mu(1,1:3) = (/ muScal, 0.0d0 , 0.0d0  /)
      mu(2,1:3) = (/ 0.0d0 , muScal, 0.0d0  /)
      mu(3,1:3) = (/ 0.0d0 , 0.0d0 , muScal /)

! ! 1D Y
!       mu(1,1) = 0.0d0
!       mu(3,3) = 0.0d0

      err = OK()

      return
      end subroutine PreisachMu
!======================================================================!
! CALCUL DU GRADIENT DE LA PERMEABILITE DIFFERENTIELLE                 !
!======================================================================!
      subroutine DPreisachMu( VP, H, dmu, err )
      implicit none
! ARGUMENTS

      type(VectorPreisach), intent(inout)          :: VP
      double precision, dimension(3), intent(in)   :: H
      double precision, dimension(3,3,3), intent(out) :: dmu             
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: i
      double precision                             :: dmuScal, normH
      double precision                             :: hbcp, hbcm

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''
      
! INITIALISATION
      from    = 'DPreisachMu'
      normH   = sqrt(H(1)*H(1) + H(2)*H(2) + H(3)*H(3))

! VERIFICATION
      if( .not. isVectorPreisachInitialized(VP) )then
         message = 'Historique de Vector Preisach non initialise'
         err = FAILURE()
         call WriteErrMessage( err, from, message )
        return
      endif

! EVALUATION DU GRADIENT DE LA PERMEABILITE DIFFERENTIELLE REVERSIBLE
      dmuScal = d2Mrev( VP%AB, normH )

! CONSTRUCTION DU TENSEUR
      dmu(1:3,1:3,1:3) = 0.0d0
      dmu(1,1,1) = dmuScal
      dmu(2,2,2) = dmuScal
      dmu(3,3,3) = dmuScal

! 1D Y
      dmu(1,1,1) = 0.0d0
      dmu(3,3,3) = 0.0d0

      err = OK()

      return
      end subroutine DPreisachMu
!======================================================================!
! CALCUL DE LA DENSITE DE FLUX MAGNETIQUE                              !
!======================================================================!
      subroutine PreisachY( VP, H, Y, err )
      implicit none
! ARGUMENTS

      type(VectorPreisach), intent(inout)          :: VP
      double precision, dimension(3), intent(in)   :: H
      double precision, dimension(3), intent(out)  :: Y              
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: i
      double precision, dimension(nbLebQuad)       :: Hi

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''

! INITIALISATION
      from    = 'PreisachY'
      Y(1:3)  = 0.0d0

! VERIFICATION
      if( .not. isVectorPreisachInitialized(VP) )then
         message = 'Historique de Vector Preisach non initialise'
         err = FAILURE()
         call WriteErrMessage( err, from, message )
        return
      endif

! EVALUATION DU GRADIENT DE LA PARTIE IRREVERSIBLE
! PROJECTION DU CHAMP
      Hi = projNorm( H )

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nbLebQuad

   ! COPIE TEMPORAIRE DE L'HISTORIQUE
         call tempScalarPreisach( VP%SP(i) )

   ! MISE A JOUR DE LA FRONTIERE DE PREISACH
         call PreisachBoundary( SPtemp, Hi(i) )

   ! COPIE VAR ET DE (alpha_n, beta_n)
         VP%SP(i)%var     = SPtemp%var
         VP%SP(i)%lastMax = SPtemp%prevMax(SPtemp%n)
         VP%SP(i)%lastMin = SPtemp%prevMin(SPtemp%n)

   ! CALCUL DE LA SOMME PARTIELLE
         if( .not. SPtemp%quickM )then
            call calcPartialSum( VP%AB, SPtemp )
         endif

   ! AJOUT DE LA CONTRIBUTION AU VECTEUR DE MAGNETISATION IRREVERSIBLE
         Y(1:3) = Y(1:3) + LebWeight(i)*LebCoord(i,1:3)*
     &      calcM( VP%AB, SPtemp )

      enddo

      err = OK()

      return
      end subroutine PreisachY
!======================================================================!
! CALCUL DE LA DENSITE DE FLUX MAGNETIQUE                              !
!======================================================================!
      subroutine DPreisachY( VP, H, dY, err )
      implicit none
! ARGUMENTS

      type(VectorPreisach), intent(inout)          :: VP
      double precision, dimension(3), intent(in)   :: H
      double precision, dimension(3,3), intent(out):: dY               
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: i

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''
      
! INITIALISATION
      from    = 'DPreisachY'
      dY(1:3,1:3) = 0.0d0

! VERIFICATION
      if( .not. isVectorPreisachInitialized(VP) )then
         message = 'Historique de Vector Preisach non initialise'
         err = FAILURE()
         call WriteErrMessage( err, from, message )
        return
      endif


! EVALUATION DU GRADIENT DE LA PARTIE IRREVERSIBLE
! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nbLebQuad

   ! AJOUT DE LA CONTRIBUTION AU GRADIENT
         dY(1:3,1:3) = dY(1:3,1:3) + LebWeight(i)*LebTensor(i,1:3,1:3)*
     &      calcDMDH( VP%AB, VP%SP(i) )

      enddo

      err = OK()

      return
      end subroutine DPreisachY
!======================================================================!
! MISE A JOUR DE LA STRUCTURE CONTENANT L'HISTORIQUE                   !
!======================================================================!
      subroutine UpdateVectorPreisach( VP, H, err )
      implicit none
! ARGUMENTS
      type(VectorPreisach), intent(inout)          :: VP
      double precision, dimension(3), intent(in)   :: H       
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: i
      double precision, dimension(nbLebQuad)       :: Hi

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = '' 
      character(len=CST_BUFFLEN)                   :: message  = ''    

! INITIALISATION
      from    = 'UpdateVectorPreisach'

! VERIFICATION
      if( .not. isVectorPreisachInitialized(VP) )then
         message = 'Historique de Vector Preisach non initialise'
         err = FAILURE()
         call WriteErrMessage( err, from, message )
        return
      endif

! PROJECTION DU CHAMP
      Hi = projNorm( H )

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nbLebQuad

! MISE A JOUR DE LA FRONTIERE DE PREISACH
         call PreisachBoundary( VP%SP(i), Hi(i) )

! CALCUL DE LA SOMME PARTIELLE ET GESTION DE LA MEMOIRE
         if( .not. VP%SP(i)%quickM )then
            call calcPartialSum( VP%AB, VP%SP(i) )
            call dynamicScalarPreisachHist( VP%SP(i), err )
            if( err/=0 ) return
         endif

      enddo

      err = OK()

      return
      end subroutine UpdateVectorPreisach
!======================================================================!
! ÉCRITURE DE L'HISTORIQUE GLOBAL DE PREISACH                          !
!======================================================================!
      subroutine WriteVectorPreisach( VP, err )
      implicit none

! ARGUMENTS
      type(VectorPreisach), intent(inout)           :: VP
      integer, intent(out)                          :: err

! VARIABLES
      integer                                       :: i, j
      character(len=16)                             :: int_format

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''
      
! INITIALISATION
      from    = 'WriteVectorPreisach'

! VERIFICATION
      if( .not. isVectorPreisachInitialized(VP) )then
         message = 'Historique de Vector Preisach non initialise'
         err = FAILURE()
         call WriteErrMessage( err, from, message )
        return
      endif
          
! BOUCLE SUR LES ORIENTATIONS DE LEBEDEV
      do i = 1, nbLebQuad

         write(IOS_HIST,'(E23.16)') VP%SP(i)%prevH
         write(IOS_HIST,'(E23.16)') VP%SP(i)%partialSum

         write(IOS_HIST,'(i0)')     size(VP%SP(i)%prevMax)
         write(IOS_HIST,'(i0)')     VP%SP(i)%n

         do j = 1, VP%SP(i)%n
            write(IOS_HIST,'(E23.16)') VP%SP(i)%prevMax(j)
            write(IOS_HIST,'(E23.16)') VP%SP(i)%prevMin(j)
         enddo

      enddo
      
      err = OK()

      return
      end subroutine WriteVectorPreisach
!======================================================================!
! LECTURE DE L'HISTORIQUE GLOBAL DE PREISACH                           !
!======================================================================!
      subroutine ReadVectorPreisach( VP, err )
      implicit none

! ARGUMENTS
      type(VectorPreisach), intent(inout)           :: VP
      integer, intent(out)                          :: err

! VARIABLES
      integer                                       :: i, j
      integer                                       :: sizePrev
      character(len=16)                             :: int_format

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''
      
! INITIALISATION
      from    = 'ReadVectorPreisach'

! VERIFICATION
      if( .not. isVectorPreisachInitialized(VP) )then
         message = 'Historique de Vector Preisach non initialise'
         err = FAILURE()
         call WriteErrMessage( err, from, message )
        return
      endif

! BOUCLE SUR LES ORIENTATIONS DE LEBEDEV
      do i = 1, nbLebQuad
         
         read(IOS_HIST,*) VP%SP(i)%prevH
         read(IOS_HIST,*) VP%SP(i)%partialSum

         read(IOS_HIST,*) sizePrev
         read(IOS_HIST,*) VP%SP(i)%n

         deallocate(VP%SP(i)%prevMax)
         deallocate(VP%SP(i)%prevMin)
         allocate( VP%SP(i)%PrevMax(sizePrev), stat=err )
         if(err==0) allocate( VP%SP(i)%prevMin(sizePrev), stat=err )
         if(err/=0)then
            message = 'memoire insuffisante'
            err = MEMORY_ERR()
            call WriteErrMessage(err, from, message)
            return
         endif

         do j = 1, VP%SP(i)%n
            read(IOS_HIST,*) VP%SP(i)%prevMax(j)
            read(IOS_HIST,*) VP%SP(i)%prevMin(j)
         enddo
   
      enddo
      
      err = OK()

      return
      end subroutine ReadVectorPreisach
!======================================================================!
! PROJECTION DE H SUR LA SPHERE                                        !
!======================================================================!
      function projNorm( H )
      implicit none
      double precision, dimension(nbLebQuad)       :: projNorm
! ARGUMENTS
      double precision, dimension(3)               :: H

! VARIABLES
      integer                                      :: i 

! BOUCLE SUR LES ORIENTATIONS DE LEBEDEV
      do i = 1, nbLebQuad

   ! PROJECTION SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
         projNorm(i) = LebCoord(i,1)*H(1) + LebCoord(i,2)*H(2) 
     &               + LebCoord(i,3)*H(3)

      enddo

      return
      end function projNorm
!======================================================================!
!                                                                      !
!======================================================================!


!----------------------------------------------------------------------!                                                                     !                     
!                   MODELE DE PREISACH SCALAIRE                        !
!----------------------------------------------------------------------!

!======================================================================!
! INITIALISATION DE L'HISTORIQUE DE PREISACH SCALAIRE                  !
!======================================================================!
      subroutine InitializeScalarPreisach( AB, SP, err )
      implicit none

! ARGUMENTS
      type(AlphaBeta), intent(inout)               :: AB
      type(ScalarPreisach), intent(inout)          :: SP
      integer, intent(out)                         :: err

! ALLOCATION DE LA MEMOIRE
      allocate(SP%prevMax(defaultSize), stat=err)
      if(err==0) allocate(SP%prevMin(defaultSize), stat=err)
      if(err /=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'InitializeScalarPreisach')
         return
      endif

! INITIALISATION
      SP%prevH      =  0.0d0
      SP%partialSum =  0.0d0
      SP%prevMax    =  0.0d0
      SP%prevMin    =  0.0d0
      SP%n = 1

      err = OK()

      return
      end subroutine InitializeScalarPreisach
!======================================================================!
! ALGORITHME PRINCIPAL DU MODELE DE PREISACH                           !
!======================================================================!
      subroutine PreisachBoundary( SP, H )
      implicit none
! ARGUMENTS
      type(ScalarPreisach),intent(inout)           :: SP
      double precision, intent(in)                 :: H

! VARIABLES
      integer                                      :: j, prevn

! COPIE DU NOMBRE DE POINTS DANS L'HISTORIQUE
      prevn  = SP%n
 
! CALCUL DES EXTREMA  
   ! CHAMP CROISSANT
      if( H > SP%prevH )then
         SP%var = 1
         do j = SP%n, 0, -1
   !   SATURATION
            if( j == 0 )then
               SP%n = 1
               SP%prevMax(1) =  ABS(H)
               SP%prevMin(1) = -ABS(H)
      ! WIPE-OUT OU CREATION D'UN NOUVEL EXTREMUM
            else if( H < SP%prevMax(j) )then
               SP%n = j+1
               SP%prevMax(SP%n) = H
               SP%prevMin(SP%n) = SP%prevMin(j)
               exit
            endif
         enddo

   ! CHAMP DECROISSANT
      else if( H < SP%prevH  )then
         SP%var = -1
         do j =  SP%n, 0, -1
      ! SATURATION
            if( j == 0 )then
               SP%n = 1
               SP%prevMax(1) =  ABS(H)
               SP%prevMin(1) = -ABS(H)
      ! WIPE-OUT OU CREATION D'UN NOUVEL EXTREMUM
            else if( H > SP%prevMin(j) )then
               SP%n = j+1
               SP%prevMax(SP%n) = SP%prevMax(j)
               SP%prevMin(SP%n) = H
               exit
            endif
         enddo
      
      endif

! MISE A JOUR DE LA VALEUR PRECEDENTE DE CHAMP
      SP%prevH = H

! DETECTION D'UN CHANGEMENT DE SP%n
      if( prevn == SP%n )then
         SP%quickM = .true.
      else
         SP%quickM = .false.
      endif

      return
      end subroutine PreisachBoundary
!======================================================================!
! CALCUL DE LA CONTRIBUTION A LA MAGNETISATION                         !
!======================================================================!
      function calcM( AB, SP )
      implicit none
      double precision                             :: calcM
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      type(ScalarPreisach)                         :: SP 
      
! VARIABLES
      integer                                      :: j
      double precision                             :: H
      
! NOTE : H = SP%prevH, CAR calcM EST APPELE APRES PreisachBoundary
      H = SP%prevH

! TERMES ESSENTIELS
      calcM = - Everett( AB, SP%prevMax(1), SP%prevMin(1) )
     &   + 2.0d0*Everett( AB, H, SP%prevMin(SP%n) )

! AJOUT DES AUTRES TERMES
      if( SP%n > 1 )then
         calcM = calcM + SP%partialSum
         if( SP%prevMin(SP%n-1) /= SP%prevMin(SP%n) )then
            calcM = calcM + 2.0d0*( 
     &         Everett( AB, SP%prevMax(SP%n), SP%prevMin(SP%n-1) ) -
     &         Everett( AB, SP%prevMax(SP%n), SP%prevMin(SP%n) )  )
         endif

      endif

      return
      end function calcM
!======================================================================!
! CALCUL DE LA SOMMATION PARTIELLE DE LA MAGNETISATION                 !
!======================================================================!
      subroutine calcPartialSum( AB, SP )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)               :: AB
      type(ScalarPreisach), intent(inout)          :: SP 
      
! VARIABLES
      integer                                      :: j
      
! INITIALISATION
      SP%PartialSum = 0.0d0

! CALCUL
      do j = 2, SP%n-1
         if( SP%prevMin(j-1) /= SP%prevMin(j) )then
            SP%partialSum = SP%partialSum + 2.0d0*(
     &         Everett( AB, SP%prevMax(j), SP%prevMin(j-1) ) - 
     &         Everett( AB, SP%prevMax(j), SP%prevMin(j) )  )
         endif
      enddo

      return
      end subroutine calcPartialSum
!======================================================================!
! CALCUL DE LA CONTRIBUTION A LA MAGNETISATION                         !
!======================================================================!
      function calcDMDH( AB, SP )
      implicit none
      double precision                             :: calcDMDH
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      type(ScalarPreisach)                         :: SP

! CHAMP CROISSANT
      if( SP%var > 0 )then
         calcDMDH = 2.0d0*
     &      DaEverett( AB, SP%lastMax, SP%lastMin )

! CHAMP DECROISSANT
      elseif( SP%var < 0 )then
         calcDMDH = -2.0d0*
     &      DbEverett( AB, SP%lastMax, SP%lastMin )

! CHAMP STAGNAGNT
      else
         calcDMDH = 
     &      DaEverett( AB, SP%lastMax, SP%lastMin ) -
     &      DbEverett( AB, SP%lastMax, SP%lastMin )
      endif
      
      return
      end function calcDMDH
!======================================================================!
! COPY TEMPORAIRE DE L'HISTORIQUE DE PREISACH                          !
!======================================================================!
      subroutine tempScalarPreisach( SP )
      implicit none
! ARGUMENTS
      type(ScalarPreisach), intent(inout)          :: SP

! VARIABLE
      integer                                      :: j

! COPIE TEMPORAIRE DE L'HISTORIQUE
      SPtemp%n     = SP%n
      SPtemp%prevH = SP%prevH
      do j = 1, SP%n 
         SPtemp%prevMax(j) = SP%prevMax(j)
         SPtemp%prevMin(j) = SP%prevMin(j)
      enddo
      SPtemp%partialSum = SP%partialSum

      return
      end subroutine tempScalarPreisach
!======================================================================!
! GESTION DYNAMIQUE DE LA MEMOIRE ATTRIBUEE POUR L'HISTORIQUE          !
!======================================================================!
      subroutine dynamicScalarPreisachHist( SP, err )
      implicit none

! ARGUMENTS
      type(ScalarPreisach)                         :: SP
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: jMax, prevSize
      double precision, dimension(:), allocatable  :: tempMax, tempMin

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''

! INITIALISATION
      from = 'dynamicScalarPreisachHist' 

! DIMENSIONS
      jMax = SP%n
      prevSize = SIZE(SP%prevMax)

! CAS POUR LA TAILLE MINIMALE  
      if( jMax < defaultSize )then
        
   ! TOUT EST OK
         if( prevSize == defaultSize )return
        
   ! REDUCTION DE LA TAILLE         
         allocate( tempMax(defaultSize), stat=err )
         if(err==0) allocate( tempMin(defaultSize), stat=err )
         if(err/=0)then
            message = 'memoire insuffisante'
            err = MEMORY_ERR()
            call WriteErrMessage( err, from, message )
            return
         endif

         tempMax(1:jMax) = SP%prevMax(1:jMax)
         tempMin(1:jMax) = SP%prevMin(1:jMax)
        
         deallocate( SP%prevMax )
         deallocate( SP%prevMin )
        
         allocate( SP%prevMax(defaultSize) )
         allocate( SP%prevMin(defaultSize) )

         SP%prevMax(1:jMax) = tempMax(1:jMax)
         SP%prevMin(1:jMax) = tempMin(1:jMax)
        
         deallocate( tempMax )
         deallocate( tempMin )

! CAS POUR TAILLE AGGRANDIE     
      else
        
   ! TOUT EST OK
         if( jMax < prevSize )return
        
   ! LA MATRICE EST PLEINE, IL FAUT L'AGGRANDIR
         allocate( tempMax(prevSize+defaultSize), stat=err )
         if(err==0) allocate( tempMin(prevSize+defaultSize), stat=err )
         if(err/=0)then
            message = 'memoire insuffisante'
            err = MEMORY_ERR()
            call WriteErrMessage( err, from, message )
            return
         endif
        
         tempMax(1:jMax) = SP%prevMax(1:jMax)
         tempMin(1:jMax) = SP%prevMin(1:jMax)
      
         deallocate( SP%prevMax )
         deallocate( SP%prevMin )
        
         allocate( SP%prevMax(prevSize+defaultSize), stat=err )
         if(err==0) allocate( 
     &      SP%prevMin(prevSize+defaultSize), stat=err )
         if(err/=0)then
            message = 'memoire insuffisante'
            err = MEMORY_ERR()
            call WriteErrMessage( err, from, message )
            return
         endif

         SP%prevMax(1:jMax) = tempMax(1:jMax)
         SP%prevMin(1:jMax) = tempMin(1:jMax)
         
         deallocate( tempMax )
         deallocate( tempMin )
      
      endif

      return
      end subroutine dynamicScalarPreisachHist
!======================================================================!
!                                                                      !
!======================================================================!


!----------------------------------------------------------------------! 
!                         EVERETT FUNCTION                             !
!----------------------------------------------------------------------! 

!======================================================================!
! EVALUATION DE LA FONCTION D'EVERETT                                  !
!======================================================================!
      function Everett( AB, Ha, Hb )
      implicit none
      double precision                             :: Everett
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      double precision                             :: Ha
      double precision                             :: Hb
       
! VARIABLES
      double precision                             :: Mirra, Mirrb
      double precision                             :: dMirra, dMirrb

! CALCUL DE LA FONCTION D'EVERETT

   ! Partie irreversible
   ! si alpha>0 et beta>0 ou alpha<0 et beta<0
      if( Ha*Hb < 0 )then
         Mirra   = Mirr(AB,Ha)
         Mirrb   = Mirr(AB,Hb)
         dMirra  = dMirr(AB,Ha)
         dMirrb  = dMirr(AB,Hb)
         Everett = 2.0d0*Mirra*Mirrb 
     &      + Ha*dMirra*Mirrb + Hb*Mirra*dMirrb
         Everett = Everett/AB%Mrem

      else
         Everett = 0.0d0

      endif

      return
      end function Everett
!======================================================================!
! EVALUATION DE LA DERIVEE DE LA FONCTION D'EVERETT                    !
!======================================================================!
      function DaEverett( AB, Ha, Hb )
      implicit none
      double precision                             :: DaEverett
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      double precision                             :: Ha
      double precision                             :: Hb

! VARIABLES
      double precision                             :: Mirrb
      double precision                             :: dMirra, dMirrb
      double precision                             :: d2Mirra

! CALCUL DE LA DERIVEE DE LA FONCTION D'EVERETT

   ! Partie irreversible
   ! si alpha>0 et beta>0 ou alpha<0 et beta<0
      if( Ha*Hb < 0 )then
         Mirrb   = Mirr(AB,Hb)
         dMirra  = dMirr(AB,Ha)
         dMirrb  = dMirr(AB,Hb)
         d2Mirra = d2Mirr(AB,Ha) 
         DaEverett = 3.0d0*dMirra*Mirrb 
     &      + Ha*d2Mirra*Mirrb + Hb*dMirra*dMirrb
         DaEverett = DaEverett/AB%Mrem
         
      else
         DaEverett = 0.0d0

      endif

      return
      end function DaEverett
!======================================================================!
! EVALUATION DE LA DERIVEE DE LA FONCTION D'EVERETT                    !
!======================================================================!
      function DbEverett( AB, Ha, Hb )
      implicit none
      double precision                             :: DbEverett
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      double precision                             :: Ha
      double precision                             :: Hb

! VARIABLES
      double precision                             :: Mirra
      double precision                             :: dMirra, dMirrb
      double precision                             :: d2Mirrb

! CALCUL DE LA DERIVEE DE LA FONCTION D'EVERETT

   ! Partie irreversible
   ! si alpha>0 et beta>0 ou alpha<0 et beta<0
      if( Ha*Hb < 0 )then
         Mirra   = Mirr(AB,Ha)
         dMirra  = dMirr(AB,Ha)
         dMirrb  = dMirr(AB,Hb)
         d2Mirrb = d2Mirr(AB,Hb) 
         DbEverett = 3.0d0*Mirra*dMirrb 
     &      + Ha*dMirra*dMirrb + Hb*Mirra*d2Mirrb
         DbEverett = DbEverett/AB%Mrem

      else
         DbEverett = 0.0d0

      endif

      return
      end function DbEverett
!======================================================================!
! FONCTION REVERSIBLE                                                  !
!======================================================================!
      function Mrev( AB, H )
      implicit none
      double precision                             :: Mrev
! ARGUMENTS
      type(AlphaBeta), intent(inout)               :: AB
      double precision, intent(in)                 :: H

! VARIABLES
      integer                                      :: i
      double precision                             :: xi

! INITIALISATION
      Mrev = -AB%Mrem

! CALCUL DE LA FONCTION REVERSIBLE
      do i = 1, AB%n
         xi = (abs(H)+AB%c(i))/AB%b(i)
         Mrev = Mrev + AB%a(i)*tanh(xi)
      enddo
      Mrev = sign(Mrev,H)

      return
      end function Mrev
!======================================================================!
! DERIVEE DE LA FONCTION REVERSIBLE                                    !
!======================================================================!
      function dMrev( AB, H )
      implicit none
      double precision                             :: dMrev
! ARGUMENTS
      type(AlphaBeta), intent(inout)               :: AB
      double precision, intent(in)                 :: H

! VARIABLES
      integer                                      :: i
      double precision                             :: xi

! INITIALISATION
      dMrev = 0.0d0

! CALCUL DE LA DERIVEE DE LA FONCTION REVERSIBLE
      do i = 1, AB%n
         xi = (abs(H)+AB%c(i))/AB%b(i)
         dMrev = dMrev + AB%a(i)/AB%b(i)/
     &      cosh(xi)**2.0d0
      enddo

      return
      end function dMrev
!======================================================================!
! DERIVEE SECONDE DE LA FONCTION REVERSIBLE                            !
!======================================================================!
      function d2Mrev( AB, H )
      implicit none
      double precision                             :: d2Mrev
! ARGUMENTS
      type(AlphaBeta), intent(inout)               :: AB
      double precision, intent(in)                 :: H

! VARIABLES
      integer                                      :: i
      double precision                             :: xi

! INITIALISATION
      d2Mrev = 0.0d0

! CALCUL DE LA FONCTION D'IRREVERSIBILITE
      do i = 1, AB%n
         xi = (abs(H)+AB%c(i))/AB%b(i)
         d2Mrev = d2Mrev - 2.0d0*AB%a(i)/AB%b(i)/AB%b(i)*
     &      tanh(xi)/cosh(xi)**2.0d0
      enddo
      d2Mrev = sign(d2Mrev,H)

      return
      end function d2Mrev
!======================================================================!
! FONCTION IRREVERSIBLE                                                !
!======================================================================!
      function Mirr( AB, H )
      implicit none
      double precision                             :: Mirr
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      double precision                             :: H

! VARIABLES
      integer                                      :: i
      double precision                             :: xi

! INITIALISATION
      Mirr = AB%Mrem

! CALCUL DE LA FONCTION IRREVERSIBLE
      do i = 1, AB%n
         xi = 2.0d0*H/AB%b(i)
         Mirr = Mirr - AB%a(i)*AB%sh2cb(i)/
     &      ( cosh(xi) + AB%ch2cb(i) )
      enddo

      return
      end function Mirr
!======================================================================!
! DERIVEE DE LA FONCTION IRREVERSIBLE                                  !
!======================================================================!
      function dMirr( AB, H )
      implicit none
      double precision                             :: dMirr
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      double precision                             :: H

! VARIABLES
      integer                                      :: i
      double precision                             :: xi

! INITIALISATION
      dMirr = 0.0d0

! CALCUL DE LA DERIVEE DE LA FONCTION IRREVERSIBLE
      do i = 1, AB%n
         xi = 2.0d0*H/AB%b(i)
         dMirr = dMirr + 2.0d0*AB%a(i)/AB%b(i)*AB%sh2cb(i)*
     &      sinh(xi)/( cosh(xi) + AB%ch2cb(i) )**2.0d0
      enddo

! CALCUL ASYMPTOTIQUE
      if( isnan(dMirr) )then
         dMirr = 0.0d0
         do i = 1, AB%n
            xi = 2.0d0*H/AB%b(i)
            if( abs(H) < 0.5d0*AB%Hinf(i) )then
               dMirr = dMirr + 2.0d0*AB%a(i)/AB%b(i)*AB%sh2cb(i)*
     &            sinh(xi)/( cosh(xi) + AB%ch2cb(i) )**2.0d0
            else
               dMirr = dMirr + 2.0d0*AB%a(i)/AB%b(i)*AB%sh2cb(i)*
     &            2.0d0*sign(exp(-abs(xi)),xi)
            endif
         enddo
      endif

      return
      end function dMirr
!======================================================================!
! DERIVEE SECONDE DE LA FONCTION IRREVERSIBLE                          !
!======================================================================!
      function d2Mirr( AB, H )
      implicit none
      double precision                             :: d2Mirr
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      double precision                             :: H

! VARIABLES
      integer                                      :: i
      double precision                             :: xi
      double precision                             :: cosh2hb, sinh2hb

! INITIALISATION
      d2Mirr = 0.0d0

! DERIVEE SECONDE DE LA FONCTION IRREVERSIBLE
      do i = 1, AB%n
         xi = 2.0d0*H/AB%b(i)
         cosh2hb = cosh(xi)
         sinh2hb = sinh(xi)
         d2Mirr = d2Mirr + 4.0d0*AB%a(i)/AB%b(i)/AB%b(i)*AB%sh2cb(i)*
     &      (cosh2hb-2.0d0*sinh2hb*sinh2hb/(cosh2hb+AB%ch2cb(i)))/
     &      (cosh2hb+AB%ch2cb(i))**2.0d0
      enddo

! CALCUL ASYMPTOTIQUE
      if( isnan(d2Mirr) )then
      d2Mirr = 0.0d0
      do i = 1, AB%n
         xi = 2.0d0*H/AB%b(i) 
         if( abs(H) < 0.5d0*AB%Hinf(i) )then
         cosh2hb = cosh(xi)
         sinh2hb = sinh(xi)
         d2Mirr = d2Mirr + 4.0d0*AB%a(i)/AB%b(i)/AB%b(i)*AB%sh2cb(i)*
     &      (cosh2hb-2.0d0*sinh2hb*sinh2hb/(cosh2hb+AB%ch2cb(i)))/
     &      (cosh2hb+AB%ch2cb(i))**2.0d0
         else
         d2Mirr = d2Mirr - 4.0d0*AB%a(i)/AB%b(i)*AB%sh2cb(i)*
     &      2.0d0*exp(-abs(xi))
            endif
         enddo
      endif

      return
      end function d2Mirr
!======================================================================!
!                                                                      !
!======================================================================!
      end module MX3DPreisachMod