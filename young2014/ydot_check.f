c     Evaluate the Young et al. 2014 ODEs (subroutine ODES1, copied unchanged
c     from doleboxcoO1D_IDL.f) at a state read from state.txt, with the
c     constants of doleboxIDLinput.dat. Writes YDOT(1..27) to ydot.txt.
      program ydotcheck
      implicit double precision (a-h,o-z)
      DOUBLE PRECISION K(55), kr9,kr10,kr11,kr12,k12,k21,k13,k31,k23
      DOUBLE PRECISION k14,k41,beta,KMIF,Y(27),YDOT(27),dum
      COMMON/BL1/ K
      COMMON /BL2/ kr9,kr10,kr11,kr12,k12,k21,k13,k31,k23,k14,k41,beta
      open(unit=11,file='doleboxIDLinput.dat',status='old')
      do i=1,9
        read(11,*) dum
      end do
      read(11,*) k12
      read(11,*) beta
      read(11,*) k21
      read(11,*) k13
      read(11,*) k31
      read(11,*) k23
      read(11,*) k41
      read(11,*) k14
      do i=1,55
        read(11,*) K(i)
      end do
      read(11,*) KMIF
      read(11,*) kr9
      read(11,*) kr10
      read(11,*) kr11
      read(11,*) kr12
      K(5)=KMIF*K(5)
      K(6)=KMIF*K(6)
      K(7)=KMIF*K(7)
      K(8)=KMIF*K(8)
      open(unit=12,file='state.txt',status='old')
      do i=1,27
        read(12,*) Y(i)
      end do
      call ODES1(27,0.0D0,Y,YDOT)
      open(unit=13,file='ydot.txt',status='unknown')
      do i=1,27
        write(13,'(1PE25.16)') YDOT(i)
      end do
      end
