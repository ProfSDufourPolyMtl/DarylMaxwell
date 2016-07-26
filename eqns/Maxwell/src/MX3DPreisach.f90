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
! LA RESOLUTION DE LA FONCTION D'EVERETT EST 2*N2+1
      integer, parameter, private                  :: N2 = 256
      double precision, private                    :: DBLN2 = 256.0d0
! NOMBRE MAXIMAL DE POINTS DANS L'HISTORIQUE
      integer, parameter, private                  :: maxPrevSize = 512
! MU0
      double precision, private                    :: mu0 = 0.0d0

!======================================================================!
! DONNEES POUR LA QUADRADURE D'INTEGRATION A LA SURFACE D'UNE SPHERE   !
!======================================================================!
      include 'MX3DLebedevO5.h'
      
!======================================================================!
! STRUCTURE DE DONNE CONTENANT L'INFORMATION D'UN MATERIAU             !
!======================================================================!
      type, private :: AlphaBeta
   ! MAGNETISATION INITIALE
      double precision,dimension(3)                :: initMsat = 0.0d0
   ! CHAMP MAG A SATURATION
      double precision                             :: Hsat     = 0.0d0
   ! PARAMETRES DE LA COURBE B-H
      double precision,dimension(3)                :: BH1      = 0.0d0
      double precision,dimension(3)                :: BH2      = 0.0d0
   ! DISCRETISATION DU CHAMP MAG
      double precision,dimension(-N2:N2)           :: h        = 0.0d0
   ! PAS DE DISCRETISATION
      double precision                             :: dh       = 0.0d0
   ! FONCTION D'EVERETT
      double precision,dimension(-N2:N2,-N2:N2)    :: E        = 0.0d0
   ! DERIVEE DE LA FONCTION D'EVERETT P/R A ALPHA
      double precision,dimension(-N2:N2,-N2:N2)    :: dEda     = 0.0d0
   ! - LA DERIVEE DE LA FONCTION D'EVERETT P/R A BETA
      double precision,dimension(-N2:N2,-N2:N2)    :: dEdb     = 0.0d0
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
   ! VALEUR PRECEDENTE DU CHAMP MAG NORMALISE ENTRE -N2 ET N2
      double precision                             :: prevH     = 0.0d0
   ! VALEUR DE LA SOMME PARTIELLE DU CALCUL DE LA MAGNETISATION
      double precision                          :: partialSum   = 0.0d0
   ! VALEURS PRECEDENTES DES MAX DE CHAMP MAG NORMALISE
      double precision,dimension(:),allocatable    :: prevMax
   ! VALEURS PRECEDENTES DES MIN DE CHAMP MAG NORMALISE
      double precision,dimension(:),allocatable    :: prevMin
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
      private                             :: Mrev
      private                             :: dMrevdH
      private                             :: projNorm

      private                             :: Everett
      private                             :: TanhEverettBuilder
      private                             :: ConvertEverettTo3D
      private                             :: GradientEverett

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
      integer                                      :: EID
      integer                                      :: i, j
      double precision                             :: Ms1, c1, r1
      double precision                             :: Ms2, c2, r2
      double precision                             :: Mr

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

   ! DIRECTION INITIALE DE MAGNETISATION
      AB%initMsat = PQParam(8:10)

   ! PARAMETRES DE LA COURBE B-H
      Ms1 = PQParam(2)
      c1  = PQParam(3)
      r1  = PQParam(4)
      Ms2 = PQParam(5)
      c2  = PQParam(6)
      r2  = PQParam(7)

! TRAITEMENT DES PARAMETRES DE LA COURBE B-H

   ! VERIFICATION DES PARAMETRES
      if( (Ms1<=0.0d0 .or. c1<=0.0d0 .or. Ms2<0.0d0 .or. c2<0.0d0) .or.
     &    (r1==0.0d0 .and. (Ms2==0.0d0 .or. c2==0.0d0 .or. r2==0.0d0))
     &   )then
         err = FAILURE()
         message = 'Parametres du modele de Preisach invalides'
         call WriteErrMessage(err, 'InitAlphaBeta', message)
         return
      endif

   ! LIMITE A SATURATION
      if( Ms2==0.0d0 .or. c2==0.0d0 .or. r2==0.0d0 )then
         AB%Hsat = (4.0d0+abs(r1))/c1
      elseif( r1==0.0d0 )then
         AB%Hsat = (4.0d0+abs(r2))/c2
      else
         AB%Hsat = max( (4.0d0+abs(r1))/c1, (4.0d0+abs(r2))/c2 )
      endif

   ! COURBE B-H SUPERIEURE (OU INFERIEURE -> SUPERIEURE)
      Mr = Ms1*tanh(r1) + Ms2*tanh(r2)
      if( Mr < 0.0d0 )then
         r1 = -r1
         r2 = -r2
      endif

   ! TRANSFERT DES PARAMETRES DANS AB
      AB%BH1(1) = Ms1
      AB%BH1(2) = c1
      AB%BH1(3) = r1
      AB%BH2(1) = Ms2
      AB%BH2(2) = c2
      AB%BH2(3) = r2

! VECTEUR ALPHA
      AB%dh = AB%Hsat/DBLN2
      do i = -N2, N2
         AB%h(i) = DBLE(i)*AB%dh
      enddo

! FONCTION D'EVERETT 1D DOUBLE TANGENTE HYPERBOLIQUE
      call TanhEverettBuilder( AB )

! CALCUL DE LA TRANSFORMEE POUR LE MODELE DE PREISACH 3D
      call ConvertEverettTo3D( AB )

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
      double precision, dimension(nbSphQuad)       :: initMsati     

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

! PROJECTION ET NORMALISATION DE LA SATURATION INITIALE 
         initMsati = projNorm( VP%AB, VP%AB%initMsat )

! BOUCLE SUR LES ORIENTATIONS DE LEBEDEV
      do i = 1, nbSphQuad

   ! INITIALISATION DU Ieme MODELE DE PREISACH SCALAIRE
         call InitializeScalarPreisach( VP%AB, VP%SP(i),
     &     initMsati(i), err )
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
      double precision, dimension(nbSphQuad)       :: Hi
      integer                                      :: var
      logical                                      :: quickM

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

! PARTIE REVERSIBLE DE L'INDUCTION
      B  = mu0*H + Mrev( VP%AB, H )

! PROJECTION ET NORMALISATION DU CHAMP
      Hi = projNorm( VP%AB, H )

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nbSphQuad

! COPIE TEMPORAIRE DE L'HISTORIQUE
         call tempScalarPreisach( VP%SP(i) )

! MISE A JOUR DE LA FRONTIERE DE PREISACH
         call PreisachBoundary( VP%AB, SPtemp, Hi(i), var, quickM )

! CALCUL DE LA SOMME PARTIELLE
         if( .not. quickM )then
            call calcPartialSum( VP%AB, SPtemp )
         endif

! AJOUT DE LA CONTRIBUTION AU VECTEUR INDUCTION
         B = B + SphWeight(i)*SphCoord(i,1:3)*calcM( VP%AB, SPtemp )

      enddo

      err = OK()

      return
      end subroutine PreisachB
!======================================================================!
! CALCUL DE LA DENSITE DE FLUX MAGNETIQUE                              ! ! A REFAIRE SANS CALCUL DE LA PREISACH BOUNDARY
!======================================================================! ! DANS LA VERSION dBdt
      subroutine PreisachMu( VP, H, mu, err )
      implicit none
! ARGUMENTS

      type(VectorPreisach), intent(inout)          :: VP
      double precision, dimension(3), intent(in)   :: H
      double precision, dimension(3,3), intent(out):: mu               
      integer, intent(out)                         :: err

! VARIABLES
      integer                                      :: i
      double precision, dimension(nbSphQuad)       :: Hi
      integer                                      :: var
      logical                                      :: quickM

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
      mu(1,1:3)      =  (/  mu0 , 0.0d0, 0.0d0 /)
      mu(2,1:3)      =  (/ 0.0d0,  mu0 , 0.0d0 /)
      mu(3,1:3)      =  (/ 0.0d0, 0.0d0,  mu0  /)

! AJOUT DE LA PARTIE REVERSIBLE
      mu = mu + dMrevdH( VP%AB, H )

! PROJECTION ET NORMALISATION DU CHAMP
      Hi = projNorm( VP%AB, H )

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nbSphQuad

! COPIE TEMPORAIRE DE L'HISTORIQUE
         call tempScalarPreisach( VP%SP(i) )

! MISE A JOUR DE LA FRONTIERE DE PREISACH
         call PreisachBoundary( VP%AB, SPtemp, Hi(i), var, quickM )

! AJOUT DE LA CONTRIBUTION AU GRADIENT
         mu = mu + SphWeight(i)*SphTensor(i,1:3,1:3)*
     &      calcDMDH( VP%AB, SPtemp, var )

      enddo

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
      double precision, dimension(nbSphQuad)       :: Hi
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

! PROJECTION ET NORMALISATION DU CHAMP
      Hi = projNorm( VP%AB, H )

! BOUCLE SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
      do i = 1, nbSphQuad

! MISE A JOUR DE LA FRONTIERE DE PREISACH
         call PreisachBoundary( VP%AB, VP%SP(i), Hi(i), var, quickM )

! CALCUL DE LA SOMME PARTIELLE ET GESTION DE LA MEMOIRE
         if( .not. quickM )then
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
      do i = 1, nbSphQuad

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
      do i = 1, nbSphQuad
         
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
! NORMALISATION DE H ENTRE -N2 ET N2 ET PROJECTION SUR LA SPHERE       !
!======================================================================!
      function projNorm( AB, H )
      implicit none
      double precision, dimension(nbSphQuad)       :: projNorm
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      double precision, dimension(3)               :: H

! VARIABLES
      integer                                      :: i 
      double precision, dimension(3)               :: HN 

! NORMALISATION
      HN(1:3) = H(1:3)/AB%dh

! BOUCLE SUR LES ORIENTATIONS DE LEBEDEV
      do i = 1, nbSphQuad

   ! PROJECTION SUR LES ORIENTATIONS DE LA QUADRATURE DE LEBEDEV
         projNorm(i) = SphCoord(i,1)*HN(1) + SphCoord(i,2)*HN(2) 
     &               + SphCoord(i,3)*HN(3)

   ! CLAMP ENTRE -N2 ET N2
         if( projNorm(i) > DBLN2 )then
            projNorm(i) = DBLN2
         elseif( projNorm(i) < -DBLN2 )then
            projNorm(i) = -DBLN2
         endif

      enddo

      return
      end function projNorm
!======================================================================!
! CALCUL DE LA PARTIE REVERSIBLE DE LA MAGNETISATION                   !
!======================================================================!
      function Mrev( AB, H )
      implicit none
      double precision, dimension(3)               :: Mrev
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      double precision, dimension(3)               :: H

! VARIABLES
      double precision                             :: normH, h1, h2

! NORME DE H
      normH = sqrt(H(1)*H(1) + H(2)*H(2) + H(3)*H(3))

! CALCUL DE LA COURBE D'ANHYSTERESIS
      if( normH < epsilon(1.0d0) )then
   ! APPROXIMATION LORSQUE LA NORME DE H TEND VERS 0
         Mrev(1:3) = 2.0d0*H(1:3)*(
     &                AB%BH1(1)*AB%BH1(2)*cosh(AB%BH1(3))**(-2.0d0)
     &              + AB%BH2(1)*AB%BH2(2)*cosh(AB%BH2(3))**(-2.0d0) )
      else
   ! CHAMPS DECALES
         h1 = AB%BH1(2)*normH
         h2 = AB%BH2(2)*normH

   ! FORMULE DOUBLE TANH
         Mrev(1:3) = AB%BH1(1)*( tanh(h1+AB%BH1(3))
     &                         + tanh(h1-AB%BH1(3)) )
     &             + AB%BH2(1)*( tanh(h2+AB%BH2(3))
     &                         + tanh(h2-AB%BH2(3)) )
         Mrev(1:3) = 0.5d0*Mrev(1:3)*H(1:3)/normH

      endif

      return
      end function Mrev
!======================================================================!
! CALCUL DU GRADIENT DE LA PARTIE REVERSIBLE DE LA MAGNETISATION       !
!======================================================================!
      function dMrevdH( AB, H )
      implicit none
      double precision, dimension(3,3)             :: dMrevdH
! ARGUMENTS
      type(AlphaBeta)                              :: AB
      double precision, dimension(3)               :: H

! VARIABLES
      double precision                             :: normH, h1, h2, dM

! NORME DE H
      normH = sqrt(H(1)*H(1) + H(2)*H(2) + H(3)*H(3))

! CALCUL DE LA DERIVEE DE LA COURBE D'ANHYSTERESIS
   ! CHAMPS DECALES
         h1 = AB%BH1(2)*normH
         h2 = AB%BH2(2)*normH

   ! DERIVEE DOUBLE TANH
         dM = AB%BH1(1)*AB%BH1(2)*( cosh(h1+AB%BH1(3))**(-2.0d0)
     &                            + cosh(h1-AB%BH1(3))**(-2.0d0) )
     &      + AB%BH2(1)*AB%BH2(2)*( cosh(h2+AB%BH2(3))**(-2.0d0)
     &                            + cosh(h2-AB%BH2(3))**(-2.0d0) )
         dM = 0.5d0*dM

! CONSTRUCTION DU TENSEUR
         dMrevdH(1,1:3) = (/ dM , 0.0d0 , 0.0d0 /)
         dMrevdH(2,1:3) = (/ 0.0d0 , dM , 0.0d0 /)
         dMrevdH(3,1:3) = (/ 0.0d0 , 0.0d0 , dM /) 

      return
      end function dMrevdH
!======================================================================!
!                                                                      !
!======================================================================!


!----------------------------------------------------------------------!                                                                     !                     
!                   MODELE DE PREISACH SCALAIRE                        !
!----------------------------------------------------------------------!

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

! CAS SATURE POSITIF
      if( initMsat > 0.0d0 )then
         SP%n = 2
         SP%prevMax(1) =  initMsat
         SP%prevMin(1) = -initMsat
         SP%prevMax(2) =  initMsat
         SP%prevMin(2) =  0.0d0

! CAS SATURE NEGATIF
      else if(  initMsat < 0.0d0 )then
         SP%n = 2
         SP%prevMax(1) = -initMsat
         SP%prevMin(1) =  initMsat
         SP%prevMax(2) =  0.0d0
         SP%prevMin(2) =  initMsat

! CAS DEMAGNETISE
      else
         SP%n = 1

      endif

      err = OK()

      return
      end subroutine InitializeScalarPreisach
!======================================================================!
! ALGORITHME PRINCIPAL DU MODELE DE PREISACH                           !
!======================================================================!
      subroutine PreisachBoundary( AB, SP, H, var, quickM )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)               :: AB
      type(ScalarPreisach),intent(inout)           :: SP
      double precision, intent(in)                 :: H
      integer, intent(out)                         :: var
      logical, intent(out)                         :: quickM

! VARIABLES
      integer                                      :: j, prevn

! COPIE DU NOMBRE DE POINTS DANS L'HISTORIQUE
      quickM = .false.
      prevn  = SP%n
 
! CALCUL DES EXTREMA  
   ! CHAMP CROISSANT
      if( H > SP%prevH )then
         var = 1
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
         var = -1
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

   ! CHAMP INCHANGE  
      else
         var = 0
      
      endif

! MISE A JOUR DE LA VALEUR PRECEDENTE DE CHAMP
      SP%prevH = H

! DETECTION D'UN CHANGEMENT DE SP%n
      if( prevn == SP%n ) quickM = .true.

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
      
! CHAMP H NORMALISE ENTRE -N2 ET N2
! NOTE : H = SP%prevH, CAR calcM EST APPELE APRES PreisachBoundary
      H = SP%prevH

! TERMES ESSENTIELS
      calcM = - Everett( SP%prevMax(1), SP%prevMin(1), AB%E )
     &   + 2.0d0*Everett( H, SP%prevMin(SP%n), AB%E )

! AJOUT DES AUTRES TERMES
      if( SP%n > 1 )then
         calcM = calcM + SP%partialSum
         if( SP%prevMin(SP%n-1) /= SP%prevMin(SP%n) )then
            calcM = calcM + 2.0d0*( 
     &         Everett( SP%prevMax(SP%n), SP%prevMin(SP%n-1), AB%E ) -
     &         Everett( SP%prevMax(SP%n), SP%prevMin(SP%n), AB%E )  )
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
     &         Everett( SP%prevMax(j), SP%prevMin(j-1), AB%E ) - 
     &         Everett( SP%prevMax(j), SP%prevMin(j), AB%E )  )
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
     &      Everett( SP%prevMax(SP%n), SP%prevMin(SP%n), AB%dEda )

! CHAMP DECROISSANT
      elseif( var < 0 )then
         calcDMDH = 2.0d0*
     &      Everett( SP%prevMax(SP%n), SP%prevMin(SP%n), AB%dEdb )

! CHAMP STAGNAGNT
      else
         calcDMDH = 
     &      Everett( SP%prevMax(SP%n), SP%prevMin(SP%n), AB%dEda ) +
     &      Everett( SP%prevMax(SP%n), SP%prevMin(SP%n), AB%dEdb )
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
!                                                                      !
!======================================================================!


!----------------------------------------------------------------------! 
!                         EVERETT FUNCTION                             !
!----------------------------------------------------------------------! 

!======================================================================!
! INTERPOLATION 2D DANS LE PLAN ALPHA-BETA                             !
!======================================================================!
      function Everett( Ha, Hb, E )
      implicit none
      double precision                             :: Everett
! ARGUMENTS
      double precision                             :: Ha
      double precision                             :: Hb
      double precision, dimension(-N2:N2,-N2:N2)   :: E
       
! VARIABLES
      double precision, dimension(4,4), save       :: LagrCarre
      double precision, dimension(3,3), save       :: LagrTrian
      logical, save                                :: init = .false.
      
      integer, dimension(4)                        :: iHa, iHb
      double precision                             :: xi, eta, xieta
      integer                                      :: k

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
      Everett = 0.0d0

! INDEX DES SOMMETS
! NOTE : LE CHAMP H EST NORMALISE ENTRE -N2 ET N2
      iHa(1) = CEILING( Ha )
      iHa(2) = iHa(1)
      iHa(3) = FLOOR( Ha )
      iHa(4) = iHa(3)

      iHb(1) = CEILING( Hb )
      iHb(2) = FLOOR( Hb )
      iHb(3) = iHb(2)
      iHb(4) = iHb(1)

! VARIABLES D'INTERPOLATION
      xi  = 1.0d0 - 2.0d0*(iHb(1)-Hb)
      eta = 1.0d0 - 2.0d0*(iHa(1)-Ha)

! CAS DEGENEREES
      if( xi == 1.0d0 .and. eta == 1.0d0 )then
         Everett = E(iHa(1),iHb(1))
         return
      elseif( xi == 1.0d0 )then
         Everett = 0.5d0*( E(iHa(1),iHb(1))*(1.0d0+eta) +
     &                     E(iHa(4),iHb(4))*(1.0d0-eta) )
         return
      elseif( eta == 1.0d0 )then
         Everett = 0.5d0*( E(iHa(1),iHb(1))*(1.0d0+xi) +
     &                     E(iHa(2),iHb(2))*(1.0d0-xi) )
         return
      endif

! TRIANGLE
      if( iHa(1) == iHb(1) )then
        do k = 1,3
          Everett = Everett + E(iHa(k),iHb(k)) * ( LagrTrian(k,1)
     &              + LagrTrian(k,2)*xi + LagrTrian(k,3)*eta )
        enddo

! CARRE
      else
        xieta = xi*eta
        do k = 1,4
          Everett = Everett + E(iHa(k),iHb(k)) * (  LagrCarre(k,1)
     &              + LagrCarre(k,2)*xi + LagrCarre(k,3)*eta 
     &              + LagrCarre(k,4)*xieta )
        enddo
      endif

      return
      end function Everett
!======================================================================!
! CONSTRUCTION DE LA FONCTION D'EVERETT HYPERBOLIQUE                   !
!======================================================================!
      subroutine TanhEverettBuilder( AB )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)               :: AB

! VARIABLES
      integer                                      :: i, a, b
      double precision                             :: Msat, Mrem
      double precision                             :: Ms1, c1, r1
      double precision                             :: Ms2, c2, r2
      double precision, dimension(-N2:N2)          :: Mp, Mm, Dm, F
      double precision, dimension(-N2:N2)          :: dMp, dMm, dDm, dF

! PARAMETRES
      Ms1 = AB%BH1(1)
      c1  = AB%BH1(2)
      r1  = AB%BH1(3)
      Ms2 = AB%BH2(1)
      c2  = AB%BH2(2)
      r2  = AB%BH2(3)

! CYCLE MAJEUR D'HYSTERESIS, IRREVERSIBILITE ET DERIVEES
      do i = -N2, N2
         Mp(i)  = Ms1*tanh(c1*AB%h(i)+r1) + Ms2*tanh(c2*AB%h(i)+r2)
         dMp(i) = Ms1*c1*cosh(c1*AB%h(i)+r1)**(-2.0d0) + 
     &            Ms2*c2*cosh(c2*AB%h(i)+r2)**(-2.0d0)
         
         Mm(i)  = Ms1*tanh(c1*AB%h(i)-r1) + Ms2*tanh(c2*AB%h(i)-r2)
         dMm(i) = Ms1*c1*cosh(c1*AB%h(i)-r1)**(-2.0d0) + 
     &            Ms2*c2*cosh(c2*AB%h(i)-r2)**(-2.0d0)

         Dm(i)  = 0.5d0*(Mp(i) - Mm(i))
         dDm(i) = 0.5d0*(dMp(i) - dMm(i))
      enddo

! MAGNETISATION A SATURATION, A REMANENCE
      Msat = Mm(N2)
      Mrem = Dm(0)

! CONSTRUCTION DE LA FONCTION D'INTERPOLATION ET SA DERIVEE
      do i = -N2, N2
         if( i >= 0 )then
            F(i)  = Dm(i)*(Mp(i)-Msat-Mrem)/(Msat*Mrem)+1.0d0
            dF(i) = (dDm(i)*(Mp(i)-Msat-Mrem)+dMp(i)*Dm(i))/(Msat*Mrem)
         else
            F(i)  = Dm(i)*(Mm(i)+Msat+Mrem)/(Msat*Mrem)-1.0d0
            dF(i) = (dDm(i)*(Mm(i)+Msat+Mrem)+dMm(i)*Dm(i))/(Msat*Mrem)
         endif
      enddo

! CONSTRUCTION DE LA FONCTION D'EVERETT 1D ET DE SA DERIVEE
! NOTES : PARTIE IRREVERSIBLE UNIQUEMENT
!         dEdb = -dEdb (On calcul - la derivee par rapport a beta)
      do a = -N2, N2
         do b = -N2, N2
            if( a >= b )then
               AB%E(a,b)    = 0.5d0*( Dm(a)*F(b) - Dm(b)*F(a) )   
               AB%dEda(a,b) = 0.5d0*( dDm(a)*F(b) - Dm(b)*dF(a) )
               AB%dEdb(a,b) = 0.5d0*( dDm(b)*F(a) - Dm(a)*dF(b) )

            else
               AB%E(a,b)    = 0.0d0
               AB%dEda(a,b) = 0.0d0
               AB%dEdb(a,b) = 0.0d0

            endif
         enddo
      enddo

      return
      end subroutine TanhEverettBuilder
!======================================================================!
! CONVERSION DE LA FONCTION D'EVERETT 1D EN 3D                         !
!======================================================================!
      subroutine ConvertEverettTo3D( AB )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)               :: AB

! VARIABLES
      integer                                      :: a, b
      double precision, dimension(-N2:N2,-N2:N2)   :: E3D

! CONVERSION DE LA FONCTION D'EVERETT
      do a = -N2, N2
         do b = -N2, N2
            if( a >= b )then
         ! REECRITURE DE MAYERGOYZ 2003 FORMULE 3.168
               E3D(a,b) = 2.0d0*AB%E(a,b) + AB%h(a)*AB%dEda(a,b)
     &                     - AB%h(b)*AB%dEdb(a,b)

            else
               E3D(a,b) = 0.0d0

            endif
         enddo
      enddo

! REMPLACEMENT DANS LA STRUCTURE DE DONNEES
      AB%E = E3D

! CALCUL DU GRADIENT DE LA FONCTION D'EVERETT 3D
      call GradientEverett( AB )


      return
      end subroutine ConvertEverettTo3D
!======================================================================!
! GRADIENT NUMERIQUE DE LA FONCTION D'EVERETT 3D                       !
!======================================================================!
      subroutine GradientEverett( AB )
      implicit none
! ARGUMENTS
      type(AlphaBeta), intent(inout)               :: AB

! VARIABLES
      integer                                      :: a, b

! DERIVEE DE EVERETT
! NOTE : AB%dEdb est en fait -dE/db pour avoir des valeurs positives
!        Les derivees sont d'ordre 1 sur les cotes et d'ordre 2 ailleurs
      do a = -N2, N2
         do b = -N2, N2
            if( a==N2 .and. b==-N2 )then
               AB%dEda(a,b) = 0.0d0
               AB%dEdb(a,b) = 0.0d0
            elseif( a==-N2 .and. b==-N2 )then
              AB%dEda(a,b) = AB%E(a+1,b)/AB%dh
              AB%dEdb(a,b) = 0.0d0
            elseif( a==N2 .and. b==N2 )then
              AB%dEda(a,b) = 0.0d0
              AB%dEdb(a,b) = AB%E(a,b-1)/AB%dh
            elseif( a == N2 )then
               AB%dEda(a,b) = 0.0d0
               AB%dEdb(a,b) = 0.5d0*( AB%E(a,b-1)-AB%E(a,b+1) )/AB%dh
            elseif( b == -N2 )then
               AB%dEda(a,b) = 0.5d0*( AB%E(a+1,b)-AB%E(a-1,b) )/AB%dh
               AB%dEdb(a,b) = 0.0d0
            elseif( a==b )then
               AB%dEda(a,b) = AB%E(a+1,b)/AB%dh
               AB%dEdb(a,b) = AB%E(a,b-1)/AB%dh
            elseif( a>b )then
               AB%dEda(a,b) = 0.5d0*( AB%E(a+1,b)-AB%E(a-1,b) )/AB%dh
               AB%dEdb(a,b) = 0.5d0*( AB%E(a,b-1)-AB%E(a,b+1) )/AB%dh
            else
               AB%dEda(a,b) = 0.0d0
               AB%dEdb(a,b) = 0.0d0
            endif
         enddo
      enddo 

      return
      end subroutine GradientEverett
!======================================================================!
!                                                                      !
!======================================================================!
      end module MX3DPreisachMod