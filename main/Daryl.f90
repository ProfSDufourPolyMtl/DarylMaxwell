      program Daryl
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use IOStreamMod 
      use NonLinSolverMod
      implicit none 

! VARIABLE(S)
      type(NLSData)                                      :: NLS
      integer                                            :: err 
      double precision                                   :: ti, tf

! HERE WE GO!
      write(IOS_STDOUT,*)
      write(IOS_STDOUT,*)

      call SplashScreen()
      
! INITIALISATION     
      call NLSInitialize(NLS, err)

! LANCEMENT DE LA SIMULATION (APOCALYPSE NOW!!!!!)
      call cpu_time(time=ti)

      call NLSSolve(NLS, err)

      call cpu_time(time=tf)
      call runtime('', ti, tf)

      write(IOS_STDOUT,*)
      if(err /= 0) stop

      write(IOS_STDOUT,'(a)') 'DESTRUCTION DU SOLVEUR'
      call NLSFinalize(NLS, err)
 
      if(err /= 0) stop

      write(IOS_STDOUT,*)
      write(IOS_STDOUT,'(a)') 'CIAO!'

      end program Daryl
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SplashScreen()
      write(IOS_STDOUT,'(a)')
     &   '       _____                                                 '
      write(IOS_STDOUT,'(a)')
     &   '      |  __ \       ___       _____   __    __  _            '
      write(IOS_STDOUT,'(a)')
     &   '      | |  \ |     / _ \     |  _  \  \ \  / / | |           '
      write(IOS_STDOUT,'(a)')
     &   '      | |  | |    / /_\ \    | |_| |   \ \/ /  | |           '
      write(IOS_STDOUT,'(a)')
     &   '      | |  | |   / _____ \   | __  /    \  /   | |           '
      write(IOS_STDOUT,'(a)')
     &   '      | |__/ |  / /     \ \  | | \ \    / /    | |____       '
      write(IOS_STDOUT,'(a)')
     &   '      |_____/  /_/       \_\ |_|  \_\  /_/     |______|      '
      write(IOS_STDOUT,'(a)')
     &   " ___________________________________________________________ "
      write(IOS_STDOUT,'(a)')
     &   "|                                                           |"
      write(IOS_STDOUT,'(a)')
     &   "| Version : VII HEAVY METAL WORM KILLER OF DEATH!           |"
      write(IOS_STDOUT,'(a)')
     &   "| Auteur  : Roland Rivard                                   |"
      write(IOS_STDOUT,'(a)')
     &   "| 2008-2013                                                 |"
      write(IOS_STDOUT,'(a)')
     &   "|___________________________________________________________|"
      write(IOS_STDOUT,'(a)')
     &   "                                                             "
      write(IOS_STDOUT,'(a)')
     &   "*************************************************************"
      write(IOS_STDOUT,'(a)')
     &   "*                   HAVE A LOT OF FUN!                      *"
      write(IOS_STDOUT,'(a)')
     &   "*************************************************************"
      return
      end subroutine SplashScreen      
!======================================================================!
!                                                                      !
!======================================================================!      
