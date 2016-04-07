      module MX3DPreisachMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use IOStreamMod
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
! Seulement necessaire si PQParam(2) = 1
! PQParam(8)   : facteur de forme en 0 (doux) et 1 (dur)

!======================================================================!

! defaultSize DOIT ETRE UNE PUISSANCE DE 2
      integer, parameter, private                  :: defaultSize = 8
! N2 = (N-1)/2  CORRESPOND A L'INDICE A SATURATION
      integer, parameter, private                  :: N2 = 127
! NOMBRE MAXIMAL DE POINTS DAS L'HISTORIQUE
      integer, parameter, private                  :: maxPrevSize = 256
! MU0
      double precision, private                    :: mu0 = 0.0d0

!======================================================================!
! DONNEES POUR LA QUADRADURE D'INTEGRATION A LA SURFACE D'UNE SPHERE   !
!======================================================================!
      integer, parameter, private                  :: nbSphQuad = 7
      double precision, dimension(nbSphQuad,3), parameter, private    
     &                                             :: SphCoord =
     &  RESHAPE( (/
     & -7.886751345948129d-01, -2.205762070287807d-01,
     &  5.738794899320330d-01,  6.593215467512507d-01,
     & -2.513620557717083d-01,  3.337409238077904d-03,
     & -9.140210117610369d-01,

     & -4.082482904638630d-01,  8.858213534489501d-01,
     & -2.205762070287806d-01,  6.197817247582926d-01,
     &  1.483772039672610d-01, -8.744811897680789d-01,
     &  4.030766689770472d-01,

     &  4.597008433809830d-01,  4.082482904638630d-01,
     &  7.886751345948129d-01,  4.256356559842868d-01,
     &  9.564524673297038d-01,  4.850479465386722d-01,
     &  4.576886480674483d-02
     &  /) , (/ nbSphQuad, 3 /) )

      double precision, dimension(nbSphQuad,3,3), parameter, private
     &                                             :: SphTensor =
     &  RESHAPE( (/
     &  6.220084679281462d-01,  4.865386310720351d-02,
     &  3.293376689646503d-01,  4.347049020104616d-01,
     &  6.318288308177938d-02,  1.113830042240774d-05,
     &  8.354344099406695d-01,

     &  3.219752754296894d-01, -1.953911142488703d-01,
     & -1.265841611808191d-01,  4.086354454157954d-01,
     & -3.729639901886880d-02, -2.918501601257343d-03,
     & -3.684205447956692d-01,

     & -3.625546245268458d-01, -9.004985943650283d-02,
     &  4.526044839633487d-01,  2.806307590560432d-01,
     & -2.404158584359170d-01,  1.618803497688882d-03,
     & -4.183370411781502d-02,

     &  3.219752754296894d-01, -1.953911142488703d-01,
     & -1.265841611808191d-01,  4.086354454157954d-01,
     & -3.729639901886880d-02, -2.918501601257343d-03,
     & -3.684205447956692d-01,

     &  1.666666666666667d-01,  7.846794702261297d-01,
     &  4.865386310720350d-02,  3.841293863443640d-01,
     &  2.201579465714218d-02,  7.647173512581947d-01,
     &  1.624708010736321d-01,

     & -1.876720834350824d-01,  3.616350532019192d-01,
     & -1.739629697668369d-01,  2.638012009845686d-01,
     &  1.419157428299695d-01, -4.241653053837016d-01,
     &  1.844836156916351d-02,

     & -3.625546245268458d-01, -9.004985943650283d-02,
     &  4.526044839633487d-01,  2.806307590560432d-01,
     & -2.404158584359170d-01,  1.618803497688882d-03,
     & -4.183370411781502d-02,

     & -1.876720834350824d-01,  3.616350532019192d-01,
     & -1.739629697668369d-01,  2.638012009845686d-01,
     &  1.419157428299695d-01, -4.241653053837016d-01,
     &  1.844836156916351d-02,

     &  2.113248654051871d-01,  1.666666666666667d-01,
     &  6.220084679281462d-01,  1.811657116451741d-01,
     &  9.148013222610781d-01,  2.352715104413826d-01,
     &  2.094788985698085d-03
     &  /) , (/ nbSphQuad, 3, 3 /) )

      double precision, dimension(nbSphQuad), parameter, private
     &                                             :: SphWeight =
     &  (/
     &  1.333333333333333d-01,  1.333333333333333d-01,
     &  1.333333333333333d-01,  1.500000000000000d-01,
     &  1.500000000000000d-01,  1.500000000000000d-01,
     &  1.500000000000000d-01
     &  /)
      
!======================================================================!
! STRUCTURE DE DONNE CONTENANT L'INFORMATION D'UN MATERIAU             !
!======================================================================!
      type, private :: AlphaBeta
      double precision,dimension(3)                :: initMsat = 0.0d0
      double precision,dimension(-N2:N2)           :: alpha    = 0.0d0
      double precision                             :: da       = 0.0d0
      double precision                             :: Asat     = 0.0d0
      double precision                             :: E0       = 0.0d0
      double precision,dimension(-N2:N2,-N2:N2)    :: E        = 0.0d0
      double precision,dimension(-N2:N2,-N2:N2)    :: dEda     = 0.0d0
      double precision,dimension(-N2:N2,-N2:N2)    :: dEdb     = 0.0d0
      double precision                             :: dble2int = 0.0d0
      logical                                      :: init = .false.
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
      integer                                      :: n         = 0
      double precision                             :: lastH     = 0.0d0
      double precision                             :: lastMax   = 0.0d0
      double precision                             :: lastMin   = 0.0d0
      integer(kind=1),dimension(:),allocatable     :: prevMax
      integer(kind=1),dimension(:),allocatable     :: prevMin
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
      double precision, dimension(3,3)             :: dMdH0    = 0.0d0
      double precision, dimension(3,3)             :: dMdH1    = 0.0d0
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

      private                             :: interpE
      private                             :: proj
      private                             :: getIndex
      private                             :: clamp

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
      integer                                      :: EverettType
      double precision                             :: coer
      double precision, dimension(-N2:N2)          :: x
      double precision                             :: dx
      double precision                             :: p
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
      mu0         = PQParam(1)
   ! CHOIX DE LA FONCTION D'EVERETT NORMALISEE
      EverettType = NINT( PQParam(2) )
   ! DIRECTION INITIALE DE MAGNETISATION
      AB%initMsat = PQParam(3:5)
   ! ALPHA A SATURATION
      AB%Asat     = 0.5d0*PQParam(6)
   ! FONCTION D'EVERETT A SATURATION
      AB%E0       = 2.0d0*PQParam(7)/mu0
   ! PARAMETRE DE COERCITIVITE POUR LA FONCTION D'EVERETT ANALYTIQUE
      coer        = PQParam(8)

! VECTEUR NORMALISE
      dx = 1.0d0/DBLE(N2)
      do i = -N2, N2
         x(i) = DBLE(i)*dx
      enddo

! CHOIX DES DONNEES
      select case( EverettType )
      case(1)

   ! FACTEUR DE FORME
         if( coer > 1.0d0 )then
            p = 2.5d0
         elseif( coer < 0.0d0 )then
            p = 0.5d0
         else
            p = 2.0d0*coer**2.0d0 + 0.5d0
         endif

         do i = -N2, N2
            do j = -N2, N2
               if( i >= j )then
                  AB%E(i,j) = 6.25d-2*( x(i)**3.0d0 - 3.0d0*x(i) -
     &               x(j)**3.0d0 + 3.0d0*x(j) )**2.0d0
                  AB%E(i,j) = AB%E(i,j)**p
               endif
            enddo
         enddo


!      case(2)
!         read ... 
!         set AB%Param(6)
!         set AB%Alpha = 0.5d0*AB%Param(6)
!         set AB%F
!         
!         err = OK()

      case default
         err = FAILURE()
         message = 'Le numero dans PQParam(2) ne correspond a&
     & aucun materiau'
         call WriteErrMessage(err, 'InitAlphaBeta', message)
         return

      end select

! MISE A L'ECHELLE DE H (3D)
      AB%alpha(-N2:N2) = AB%Asat*x(-N2:N2)
      AB%da            = AB%alpha(1)-AB%alpha(0)

! MISE A L'ECHELLE DE B (3D)
      AB%E = AB%E0*AB%E

! DERIVEE DE EVERETT
      do i = -N2, N2
         do j = -N2, N2
            if( i==N2 .and. j==-N2 )then
               AB%dEda(i,j) = 0.0d0
               AB%dEdb(i,j) = 0.0d0
            elseif( i==-N2 .and. j==-N2 )then
              AB%dEda(i,j) = AB%E(i+1,j)/AB%da
              AB%dEdb(i,j) = 0.0d0
            elseif( i==N2 .and. j==N2 )then
              AB%dEda(i,j) = 0.0d0
              AB%dEdb(i,j) = AB%E(i,j-1)/AB%da
            elseif( i == N2 )then
               AB%dEda(i,j) = 0.0d0
               AB%dEdb(i,j) = 0.5d0*( AB%E(i,j-1)-AB%E(i,j+1) )/AB%da
            elseif( j == -N2 )then
               AB%dEda(i,j) = 0.5d0*( AB%E(i+1,j)-AB%E(i-1,j) )/AB%da
               AB%dEdb(i,j) = 0.0d0
            elseif( i==j )then
               AB%dEda(i,j) = 0.5d0*( AB%E(i+1,j)-AB%E(i,j-1) )/AB%da
               AB%dEdb(i,j) = 0.5d0*( AB%E(i,j-1)-AB%E(i+1,j) )/AB%da
            elseif( i>j )then
               AB%dEda(i,j) = 0.5d0*( AB%E(i+1,j)-AB%E(i-1,j) )/AB%da
               AB%dEdb(i,j) = 0.5d0*( AB%E(i,j-1)-AB%E(i,j+1) )/AB%da
            endif
         enddo
      enddo 

! COEFFICIENTS D'INTERPOLATION
      AB%dble2int = 2.0d0*DBLE(N2)/(AB%alpha(N2)-AB%alpha(-N2))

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
         if( isAlphaBetaInitialized(ABDomains(material)%AB) )then
            ABDomains(material)%AB%init = .false.
            deallocate(ABDomains(material)%AB)
            nullify(ABDomains(material)%AB)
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
      double precision                             :: initMsati     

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
      allocate( VP%SP(nbSphQuad), stat=err )
      if(err/=0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage( err, from, message )
         return
      endif

! BOUCLE SUR LES ORIENTATIONS DE LEBEDEV
      do i = 1, nbSphQuad

   ! PROJECTION DE LA DIRECTION DE SATURATION INITIALE 
         initMsati = proj( VP%AB%initMsat, i )

   ! INITIALISATION DU Ieme MODELE DE PREISACH SCALAIRE
         call InitializeScalarPreisach( VP%AB, VP%SP(i),
     &     initMsati, err )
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
      do i = 1, nbSphQuad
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
      double precision                             :: Hi, indHi, Mi
      integer                                      :: var
      logical                                      :: quickM
      double precision, dimension(3)               :: M

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''

! INITIALISATION
      from    = 'PreisachB'

! VERIFICATION
      if( .not. isVectorPreisachInitialized(VP) )then
         message = 'Historique de Vector Preisach non initialise'
         err = FAILURE()
         call WriteErrMessage( err, from, message )
        return
      endif

! INITIALISATION DE LA MAGNETISATION ET DU GRADIENT
      M(1:3) = 0.0d0

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nbSphQuad

! PROJECTION DU CHAMP DANS L'ORIENTATION CONSIDEREE
         Hi    = proj( H, i )
         Hi    = clamp( Hi, -VP%AB%Asat, VP%AB%Asat )
         indHi = getIndex( VP%AB, Hi )

! COPIE TEMPORAIRE DE L'HISTORIQUE
         call tempScalarPreisach( VP%SP(i) )

! MISE A JOUR DE LA FRONTIERE DE PREISACH
         call PreisachBoundary( VP%AB, SPtemp, Hi, indHi,
     &      var, quickM )

! AJOUT DE LA CONTRIBUTION AU VECTEUR MAGNETISATION
         M = M + SphWeight(i)*SphCoord(i,1:3)*
     &          calcM( VP%AB, SPtemp, Hi, indHi, quickM )

      enddo

! CALCUL DE LA DENSITE DE FLUX
      B = mu0*(H+M)

      err = OK()

      return
      end subroutine PreisachB
! !======================================================================!
! ! CALCUL DE LA DENSITE DE FLUX MAGNETIQUE (VERSION DBDT)               !
! !======================================================================!
!       subroutine PreisachB( VP, H, B, err )
!       implicit none
! ! ARGUMENTS

!       type(VectorPreisach), intent(inout)          :: VP
!       double precision, dimension(3), intent(in)   :: H
!       double precision, dimension(3), intent(out)  :: B               
!       integer, intent(out)                         :: err

! ! VARIABLES
!       type(VectorPreisach)                         :: VPtmp
!       integer                                      :: i
!       double precision                             :: Hi, indHi, Mi
!       integer                                      :: var
!       logical                                      :: quickM
!       double precision, dimension(3)               :: M
!       double precision, dimension(3,3)             :: dMdH

! ! GESTION DES ERREURS
!       character(len=CST_BUFFLEN)                   :: from     = ''
!       character(len=CST_BUFFLEN)                   :: message  = ''
      
! ! INITIALISATION
!       from    = 'PreisachB'

! ! VERIFICATION
!       if( .not. isVectorPreisachInitialized(VP) )then
!          message = 'Historique de Vector Preisach non initialise'
!          err = FAILURE()
!          call WriteErrMessage( err, from, message )
!         return
!       endif

! ! INITIALISATION DE LA MAGNETISATION ET DU GRADIENT
!       M    = 0.0d0
!       dMdH = 0.0d0

! ! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
!       do i = 1, nbSphQuad

! ! PROJECTION DU CHAMP DANS L'ORIENTATION CONSIDEREE
!          Hi    = proj( H, i )
!          Hi    = clamp( Hi, -VP%AB%Asat, VP%AB%Asat )
!          indHi = getIndex( VP%AB, Hi )

! ! COPIE TEMPORAIRE DE L'HISTORIQUE
!          call tempScalarPreisach( VP%SP(i) )

! ! MISE A JOUR DE LA FRONTIERE DE PREISACH
!          call PreisachBoundary( VP%AB, VP%SP(i), Hi, indHi,
!      &      var, quickM )

! ! AJOUT DE LA CONTRIBUTION AU VECTEUR MAGNETISATION
!          M = M + SphWeight(i)*SphCoord(i,1:3)*
!      &      calcM( VP%AB, VP%SP(i), Hi, indHi, quickM )

! ! AJOUT DE LA CONTRIBUTION AU GRADIENT
!          dMdH = dMdH + SphWeight(i)*SphTensor(i,1:3,1:3)*
!      &      calcDMDHi( VP%AB, VP%SP(i), var )

!       enddo

! ! CALCUL DE LA DENSITE DE FLUX
!       B = mu0*(H+M)

! ! MISE A JOUR DU GRADIENT
!       VP%dMdH0 = VP%dMdH1
!       VP%dMdH1 = dHdH

!       err = OK()

!       return
!       end subroutine PreisachB
!======================================================================!
! CALCUL DE LA DENSITE DE FLUX MAGNETIQUE                              !
!======================================================================!
      subroutine PreisachMu( VP, H, mu, err )
      implicit none
! ARGUMENTS

      type(VectorPreisach), intent(inout)          :: VP
      double precision, dimension(3), intent(in)   :: H
      double precision, dimension(3,3), intent(out):: mu               
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: i
      double precision                             :: Hi, indHi, Mi
      integer                                      :: var
      logical                                      :: quickM
      double precision, dimension(3,3)             :: dMdH

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''
      
! INITIALISATION
      from    = 'PreisachMu'

! VERIFICATION
      if( .not. isVectorPreisachInitialized(VP) )then
         message = 'Historique de Vector Preisach non initialise'
         err = FAILURE()
         call WriteErrMessage( err, from, message )
        return
      endif

! INITIALISATION DE LA PERMEABILITE ET DU GRADIENT
      dMdH(1:3,1:3)  = 0.0d0
      mu(1,1:3)      =  (/  mu0 , 0.0d0, 0.0d0 /)
      mu(2,1:3)      =  (/ 0.0d0,  mu0 , 0.0d0 /)
      mu(3,1:3)      =  (/ 0.0d0, 0.0d0,  mu0  /)

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nbSphQuad

! PROJECTION DU CHAMP DANS L'ORIENTATION CONSIDEREE
         Hi    = proj( H, i )
         Hi    = clamp( Hi, -VP%AB%Asat, VP%AB%Asat )
         indHi = getIndex( VP%AB, Hi )

! COPIE TEMPORAIRE DE L'HISTORIQUE
         call tempScalarPreisach( VP%SP(i) )

! MISE A JOUR DE LA FRONTIERE DE PREISACH
         call PreisachBoundary( VP%AB, SPtemp, Hi, indHi,
     &      var, quickM )

! AJOUT DE LA CONTRIBUTION AU GRADIENT
         dMdH = dMdH + SphWeight(i)*SphTensor(i,1:3,1:3)*
     &      calcDMDH( VP%AB, SPtemp, var )

      enddo

! CALCUL DE LA PERMEABILITE DIFFERENTIELLE
      mu = mu + mu0*dMdH

      err = OK()

      return
      end subroutine PreisachMu
! !======================================================================!
! ! CALCUL DE LA PERMEABILITE DIFFERENTIELLE (VERSION DBDT)              !
! !======================================================================!
!       subroutine PreisachMu( VP, mu, err )
!       implicit none
! ! ARGUMENTS

!       type(VectorPreisach), pointer, intent(inout) :: VP
!       double precision, dimension(3,3), intent(out):: mu               
!       integer, intent(out)                         :: err

!       mu =  (/  mu0 , 0.0d0, 0.0d0
!      &         0.0d0,  mu0 , 0.0d0
!      &         0.0d0, 0.0d0,  mu0  /)

!       mu = mu + mu0*VP%dMdH0

!       err = OK()

!       return
!       end subroutine PreisachMu
!======================================================================!
! CALCUL DE LA VARIATION DE MU POUR LA METHODE DE NEWTON               !
!======================================================================!
      subroutine DPreisachMu( VP, HVI, k, H, dmu, err )
      implicit none 
! ARGUMENTS
      type(VectorPreisach), intent(inout)             :: VP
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

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''
      
! INITIALISATION
      from    = 'DPreisachMu'

! VERIFICATION
      if( .not. isVectorPreisachInitialized(VP) )then
         message = 'Historique de Vector Preisach non initialise'
         err = FAILURE()
         call WriteErrMessage( err, from, message )
        return
      endif

! INITIALISATION
      invDu = 0.5d0/CST_DU
      
! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiH = getNbVI(HVI)

      do i = 1, nbPhiH
! ON SHIFT A DROITE DE dU 
         call ShiftBkVI( HVI, CST_DU, H(1:3), i, k, HdUn(1:3), err )
         call PreisachMu( VP, HdUn(1:3), muP(1:3,1:3), err )

! ON SHIFT A GAUCHE DE dU 
         call ShiftBkVI( HVI,-CST_DU, H(1:3), i, k, HdUn(1:3), err )
         call PreisachMu( VP, HdUn(1:3), muM(1:3,1:3), err )

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE           
         dmu(i,1:3,1:3) = (muP - muM)*invDu           
      enddo 

      return
      end subroutine DPreisachMu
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
      double precision                             :: Hi, indHi, Mi
      integer                                      :: var
      logical                                      :: quickM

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

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nbSphQuad

! PROJECTION DU CHAMP DANS L'ORIENTATION CONSIDEREE
         Hi = proj( H, i )
         Hi = clamp( Hi, -VP%AB%Asat, VP%AB%Asat )
         indHi  = getIndex( VP%AB, Hi )

! MISE A JOUR DE LA FRONTIERE DE PREISACH
         call PreisachBoundary( VP%AB, VP%SP(i), Hi, indHi,
     &      var, quickM )

! CALCUL DE LA SOMME PARTIELLE ET GESTION DE LA MEMOIRE
         if( .not. quickM )then
            call calcPartialSum( VP%AB, VP%SP(i) )
            call dynamicScalarPreisachHist( VP%SP(i), err )
            if( err/=0 ) return
         endif

      enddo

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
      do i = 1, nbSphQuad

   ! ECRITURE DES DOUBLES PRECISIONS
         write(IOS_HIST,'(E23.16)') VP%SP(i)%lastH
         write(IOS_HIST,'(E23.16)') VP%SP(i)%lastMax
         write(IOS_HIST,'(E23.16)') VP%SP(i)%lastMin
         write(IOS_HIST,'(E23.16)') VP%SP(i)%partialSum

   ! ECRITURE DES ENTIERS
         write(IOS_HIST,'(i0)')     size(VP%SP(i)%prevMax)
         write(IOS_HIST,'(i0)')     VP%SP(i)%n

         if( VP%SP(i)%n > 1 )then
            write(int_format,'(a1,i0,a3)') '(',VP%SP(i)%n-1,'i5)'
            write(IOS_HIST,trim(int_format)) 
     &         ( VP%SP(i)%prevMax(j), j=1,VP%SP(i)%n-1 )
            write(IOS_HIST,trim(int_format))
     &      ( VP%SP(i)%prevMin(j), j=1,VP%SP(i)%n-1 )
         endif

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
      do i = 1, nbSphQuad
         
   ! LECTURE DES DOUBLE PRECISION
         read(IOS_HIST,*) VP%SP(i)%lastH
         read(IOS_HIST,*) VP%SP(i)%lastMax
         read(IOS_HIST,*) VP%SP(i)%lastMin
         read(IOS_HIST,*) VP%SP(i)%partialSum

   ! LECTURE DES ENTIERS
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

         if( VP%SP(i)%n > 1 )then
            write(int_format,'(a1,i0,a3)') '(',VP%SP(i)%n-1,'i5)'
            read(IOS_HIST,trim(int_format))
     &         VP%SP(i)%prevMax(1:(VP%SP(i)%n-1)) 
            read(IOS_HIST,trim(int_format))
     &         VP%SP(i)%prevMin(1:(VP%SP(i)%n-1))
         endif
   
      enddo
      
      err = OK()

      return
      end subroutine ReadVectorPreisach
!======================================================================!
!                                                                      !
!======================================================================!

!======================================================================!
!                                                                      !
!                     MODELE DE PREISACH SCALAIRE                      !
!                                                                      !
!======================================================================!

!======================================================================!
! INITIALISATION DE L'HISTORIQUE DE PREISACH SCALAIRE                  !
!======================================================================!
      subroutine InitializeScalarPreisach( AB, SP, initMsat, err )
      implicit none

! ARGUMENTS
      type(AlphaBeta), intent(inout)               :: AB
      type(ScalarPreisach), intent(inout)          :: SP
      double precision, intent(in)                 :: initMsat
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: j
    
! PARAMETRES DU CAS DEMAGNETISE
      integer, parameter                           :: pas      = 8
      integer, parameter                           :: offset   = 2
      integer, parameter                           :: lastMax0 = 2

! ALLOCATION DE LA MEMOIRE
      allocate(SP%prevMax(40), stat=err)
      if(err==0) allocate(SP%prevMin(40), stat=err)
      if(err /=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'InitializeScalarPreisach')
         return
      endif
      
! E(alpha_0,beta_0)
      SP%prevMax(1) =  N2
      SP%prevMin(1) = -N2

! CAS SATURE POSITIF
      if( initMsat > 0.0d0 )then
         SP%n = 2
         SP%lastMax = AB%Asat
         SP%lastMin = 0.0d0

! CAS SATURE NEGATIF
      else if (  initMsat < 0.0d0 ) then
         SP%n = 2
         SP%lastMax = 0.0d0
         SP%lastMin = -AB%Asat

! CAS DEMAGNETISE
      else
         SP%n = 33

      ! INITIALISATION DE LA FRONTIERE DE PREISACH
         do j = 1 , 15
            SP%prevMax(2*j)   =  N2+1 - j*pas + offset
            SP%prevMax(2*j+1) =  SP%prevMax(2*j)
            SP%prevMin(2*j)   =  SP%prevMin(2*j-1)
            SP%prevMin(2*j+1) = -(N2+1) + j*pas + offset
         enddo

         SP%prevMax(32) = lastMax0
         SP%prevMin(32) = SP%prevMin(31)
         SP%lastMax = AB%alpha( lastMax0 )
         SP%lastMin = 0.0d0

      ! INITIALISATION DE LA SOMME PARTIELLE
         call calcPartialSum( AB, SP )
    
      endif

      err = OK()
      
      return
      end subroutine InitializeScalarPreisach
!======================================================================!
! ALGORITHME PRINCIPAL DU MODELE DE PREISACH                           !
!======================================================================!
      subroutine PreisachBoundary( AB, SP, H, indH, var, quickM )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)               :: AB
      type(ScalarPreisach),intent(inout)           :: SP
      double precision, intent(in)                 :: H
      double precision, intent(in)                 :: indH
      integer, intent(out)                         :: var
      logical, intent(out)                         :: quickM

! VARIABLES
      integer                                      :: j, lastn

! COPIE DU NOMBRE DE POINTS DANS L'HISTORIQUE
      quickM = .false.
      lastn  = SP%n

 
! CALCUL DES EXTREMA  
   ! CHAMP CROISSANT
      if( H > SP%lastH )then
         var = 1
         do j = SP%n, 0, -1
   !   SATURATION
            if( j == 0 )then
                SP%n = 1
                SP%lastMax = AB%Asat
                SP%lastMin =-AB%Asat
      ! CHANGEMENT DE DERIVEE, CREATION D'UN NOUVEL EXTREMUM
            else if( j == SP%n )then
               if( H < SP%lastMax )then
                  SP%n = j+1
                  SP%prevMax(j) = NINT(getIndex( AB, SP%lastMax ))
                  SP%prevMin(j) = FLOOR(getIndex( AB, SP%lastMin ))
                  SP%lastMax    = H
                  SP%lastMin    = AB%alpha( SP%prevMin(j) )
                  exit
               endif
      ! WIPE-OUT
            else if( indH < DBLE(SP%prevMax(j)) )then
               SP%n = j+1
               SP%lastMax = H
               SP%lastMin = AB%alpha( SP%prevMin(j) )
               exit
            endif
         enddo

   ! CHAMP DECROISSANT
      else if( H < SP%lastH  )then
         var = -1
         do j =  SP%n, 0, -1
      ! SATURATION
            if( j == 0 )then
                SP%n = 1
                SP%lastMax = AB%Asat
                SP%lastMin =-AB%Asat
      ! CHANGEMENT DE DERIVEE, CREATION D'UN NOUVEL EXTREMUM
            else if( j == SP%n )then
               if( H > SP%lastMin )then
                  SP%n = j+1
                  SP%prevMax(j) = CEILING(getIndex( AB, SP%lastMax ))
                  SP%prevMin(j) = NINT(getIndex( AB, SP%lastMin ))
                  SP%lastMax = AB%alpha( SP%prevMax(j) )
                  SP%lastMin = H
                  exit
               endif
      ! WIPE-OUT
            else if( indH > DBLE(SP%prevMin(j)) )then
               SP%n = j+1
               SP%lastMax = AB%alpha( SP%prevMax(j) )
               SP%lastMin = H
               exit
            endif
         enddo

   ! CHAMP INCHANGE  
      else
         var = 0
      
      endif

! MISE A JOUR DE LA VALEUR PRECEDENTE DE CHAMP
      SP%lastH = H

! DETECTION D'UN CHANGEMENT DE SP%n
      if( lastn == SP%n ) quickM = .true.

      return
      end subroutine PreisachBoundary
!======================================================================!
! CALCUL DE LA CONTRIBUTION A LA MAGNETISATION                         !
!======================================================================!
      function calcM( AB, SP, H, indH, quickM )
      implicit none
      double precision                             :: calcM
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      type(ScalarPreisach)                         :: SP 
      double precision                             :: H, indH
      logical                                      :: quickM
      
! VARIABLES
      integer                                      :: j
      
! INITIALISATION
      calcM = -AB%E0

! CAS SATURE      
      if( SP%n == 1 )then
        calcM = calcM + 2.0d0*AB%E( NINT(indH), -N2 )

! AUTRES CAS
      else

! CALCUL DE LA SOMME PARTIELLE SI NECESSAIRE
         if( .not. quickM )then
            call calcPartialSum( AB, SP )
         endif

! AJOUT DE LA SOMME PARTIELLE
         calcM = calcM + SP%partialSum

! AJOUT DES DERNIERS TERMES INTERPOLLES
         if( AB%alpha( SP%prevMin(SP%n-1) ) /= SP%lastMin )then
            calcM = calcM + 2.0d0*( 
     &         interpE( AB, SP%lastMax,
     &            AB%alpha( SP%prevMin(SP%n-1) ), AB%E ) -
     &         interpE( AB, SP%lastMax, SP%lastMin, AB%E )  )
         endif

         calcM = calcM + 2.0d0*
     &      interpE( AB, H, SP%lastMin, AB%E )

      endif

      return
      end function calcM
!======================================================================!
! CALCUL DE LA SOMMATION PARTIELLE DE LA MAGNETISATION                 !
!======================================================================!
      subroutine calcPartialSum( AB, SP )
      implicit none
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      type(ScalarPreisach)                         :: SP 
      
! VARIABLES
      integer                                      :: j
      
! INITIALISATION
      SP%PartialSum = 0.0d0

! CALCUL
      do j = 2, SP%n-1
         if( SP%prevMin(j-1) /= SP%prevMin(j) )then
            SP%partialSum = SP%partialSum + 2.0d0*(
     &         AB%E( SP%prevMax(j), SP%prevMin(j-1) ) - 
     &         AB%E( SP%prevMax(j), SP%prevMin(j) )  )
         endif
      enddo

      return
      end subroutine calcPartialSum
!======================================================================!
! CALCUL DE LA CONTRIBUTION A LA MAGNETISATION                         !
!======================================================================!
      function calcDMDH( AB, SP, var )
      implicit none
      double precision                             :: calcDMDH
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      type(ScalarPreisach)                         :: SP
      integer                                      :: var
      

! CHAMP CROISSANT
      if( var > 0 )then
         calcDMDH = 2.0d0*
     &      interpE( AB, SP%lastMax, SP%lastMin, AB%dEda )

! CHAMP DECROISSANT
      elseif( var < 0 )then
         calcDMDH = 2.0d0*
     &      interpE( AB, SP%lastMax, SP%lastMin, AB%dEdb )

! CHAMP STAGNAGNT
      else
         calcDMDH = 
     &      interpE( AB, SP%lastMax, SP%lastMin, AB%dEda ) +
     &      interpE( AB, SP%lastMax, SP%lastMin, AB%dEdb )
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
      SPtemp%n          = SP%n
      SPtemp%lastH      = SP%lastH
      SPtemp%lastMax    = SP%lastMax
      SPtemp%lastMin    = SP%lastMin
      do j = 1, SP%n-1   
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
      integer(kind=1), dimension(:), allocatable   :: tempMax, tempMin

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                   :: from     = ''
      character(len=CST_BUFFLEN)                   :: message  = ''

! INITIALISATION
      from = 'dynamicScalarPreisachHist' 

! DIMENSIONS
      jMax = SP%n-1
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
         if(err /=0)then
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
! INTERPOLATION 2D DANS LE PLAN ALPHA-BETA                             !
!======================================================================!
      function interpE( AB, Ha, Hb, E )
      implicit none
      double precision                             :: interpE
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      double precision                             :: Ha
      double precision                             :: Hb
      double precision, dimension(-N2:N2,-N2:N2)   :: E
       
! VARIABLES
      double precision, dimension(4,4), save       :: LagrCarre
      double precision, dimension(3,3), save       :: LagrTrian
      logical, save                                :: init = .false.
      
      double precision                             :: iHa, iHb
      integer(kind=1), dimension(4)                :: indHa, indHb
      double precision                             :: xi, eta, xieta
      integer                                      :: i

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
      interpE = 0.0d0

! CALCUL DES INDEX ASSOCIES
      iHa = getIndex(AB,Ha)
      iHb = getIndex(AB,Hb)

! CORRECTION D'ARRONDIS
      if( Hb > Ha )then         
         indHa(1) = CEILING( iHa )
         indHa(2) = indHa(1)
         indHa(3) = FLOOR( iHa )
         indHa(4) = indHa(3)

         indHb(1) = CEILING( iHa )
         indHb(2) = FLOOR( iHa )
         indHb(3) = indHb(2)
         indHb(4) = indHb(1)

! CAS NORMAL
      else
         indHa(1) = CEILING( iHa )
         indHa(2) = indHa(1)
         indHa(3) = FLOOR( iHa )
         indHa(4) = indHa(3)

         indHb(1) = CEILING( iHb )
         indHb(2) = FLOOR( iHb )
         indHb(3) = indHb(2)
         indHb(4) = indHb(1)
      endif

      xi  = 1.0d0 - 2.0d0*(indHb(1)-iHb)
      eta = 1.0d0 - 2.0d0*(indHa(1)-iHa)

! CAS DEGENEREES
      if( xi == 1.0d0 .and. eta == 1.0d0 )then
         interpE = E(indHa(1),indHb(1))
         return
      elseif( xi == 1.0d0 )then
         interpE = 0.5d0*( E(indHa(1),indHb(1))*(1.0d0+eta) +
     &                     E(indHa(4),indHb(4))*(1.0d0-eta) )
         return
      elseif( eta == 1.0d0 )then
         interpE = 0.5d0*( E(indHa(1),indHb(1))*(1.0d0+xi) +
     &                     E(indHa(2),indHb(2))*(1.0d0-xi) )
         return
      endif

! TRIANGLE
      if( indHa(1) == indHb(1) )then
        do i = 1,3
          interpE = interpE + E(indHa(i),indHb(i)) * ( LagrTrian(i,1)
     &              + LagrTrian(i,2)*xi + LagrTrian(i,3)*eta )
        enddo

! CARRE
      else
        xieta = xi*eta
        do i = 1,4
          interpE = interpE + E(indHa(i),indHb(i)) * (  LagrCarre(i,1)
     &              + LagrCarre(i,2)*xi + LagrCarre(i,3)*eta 
     &              + LagrCarre(i,4)*xieta )
        enddo
      endif

      return
      end function interpE
!======================================================================!
! PROJECTION SUR L'ORIENTATION i                                       !
!======================================================================!
      function proj( H, i )
      implicit none
      double precision                             :: proj
! ARGUMENTS
      double precision, dimension(3)               :: H
      integer                                      :: i  
      
      proj = SphCoord(i,1)*H(1)+SphCoord(i,2)*H(2)+SphCoord(i,3)*H(3)

      return
      end function proj
!======================================================================!
! CALCUL DE L'INDEX LE PLUS PRES                                       !
!======================================================================!
      function getIndex( AB, H )
      implicit none
      double precision                             :: getIndex
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      double precision                             :: H  

      if( H >= AB%Asat )then
        getIndex = DBLE(N2)
      else if( H <= -AB%Asat )then
        getIndex = DBLE(-N2)
      else
        getIndex = AB%dble2int*H
      endif

      return
      end function getIndex
!======================================================================!
! CLAMP x ENTRE x0 ET x1                                               !
!======================================================================!
      function clamp( x, x0, x1 )
      implicit none
      double precision                             :: clamp
! ARGUMENTS
      double precision                             :: x, x0, x1
      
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
!                                                                      !
!======================================================================!
      end module MX3DPreisachMod