      program unitTest13
!
!     Check the stable integral diagnostic API in counting and normal builds,
!     including hand-counted recurrence work and independent snapshot ownership.
!
!     H. P. Hratchian, 2026.
!
      use iso_fortran_env, only: int64,real64
      use MQC_Integrals, only: MQC_CGTF,MQC_gtoBasisSet,  &
        MQC_IntegralCounters,MQC_Integrals_CountingEnabled,  &
        MQC_Integrals_ResetCounters,MQC_Integrals_GetCounters,  &
        MQC_Overlap_CGFT,MQC_Overlap_Primitive_XYZ_OS,basisSetOverlapMatrix
      implicit none
      type(MQC_CGTF)::sShell,pShell
      type(MQC_gtoBasisSet)::basis
      type(MQC_IntegralCounters)::snapshot,saved
      real(real64)::center(3),coefficient(1),alpha(1),sij(3,3)
      real(real64)::mu,p,xab,xpa,xpb
      real(real64),allocatable::block(:,:)
      logical::haveSij(3,3),enabled
      integer(int64)::i,j,unit,ios
      integer(int64)::expectedVRR(0:2,0:2),expectedHits(0:2,0:2)
      character(len=200)::line,expectedMode
!
      enabled = MQC_Integrals_CountingEnabled()
      if(command_argument_count().gt.0) then
        call get_command_argument(1,expectedMode)
        select case(trim(expectedMode))
        case('on')
          if(.not.enabled) error stop 'Expected counting-enabled library.'
        case('off')
          if(enabled) error stop 'Expected counting-disabled library.'
        case default
          error stop 'Expected on or off argument.'
        end select
      endIf
      snapshot = MQC_Integrals_GetCounters()
      call check(snapshot,[0_int64,0_int64,0_int64,0_int64,0_int64,  &
        0_int64,0_int64,0_int64,0_int64],'initial state')
      center = 0.0_real64
      coefficient = 1.0_real64
      alpha = 0.75_real64
      call sShell%init(0_int64,center,coefficient,alpha)
      snapshot = MQC_Integrals_GetCounters()
      call check(snapshot,[3_int64,0_int64,0_int64,1_int64,1_int64,  &
        1_int64,1_int64,3_int64,0_int64],'normalization included')
      call pShell%init(1_int64,center,coefficient,alpha)
!
!     Reset after initialization to measure only explicit shell-pair calls.
!
      call MQC_Integrals_ResetCounters()
      call MQC_Overlap_CGFT(sShell,sShell,block)
      if(abs(block(1,1)-1.0_real64).gt.1.0e-12_real64)  &
        error stop 's-s normalization changed.'
      saved = MQC_Integrals_GetCounters()
      call check(saved,[3_int64,0_int64,0_int64,1_int64,1_int64,  &
        1_int64,1_int64,3_int64,0_int64],'s-s')
      call MQC_Overlap_CGFT(sShell,sShell,block)
      snapshot = MQC_Integrals_GetCounters()
      call check(snapshot,[6_int64,0_int64,0_int64,2_int64,2_int64,  &
        2_int64,2_int64,6_int64,0_int64],'cumulative s-s')
      call check(saved,[3_int64,0_int64,0_int64,1_int64,1_int64,  &
        1_int64,1_int64,3_int64,0_int64],'snapshot is independent')
      saved%nVRR = 999_int64
      snapshot = MQC_Integrals_GetCounters()
      if(snapshot%nVRR.ne.0_int64) error stop 'Snapshot aliases accumulator.'
      call MQC_Integrals_ResetCounters()
      call MQC_Overlap_CGFT(pShell,sShell,block)
      if(maxval(abs(block)).gt.1.0e-12_real64) error stop 'p-s parity changed.'
      snapshot = MQC_Integrals_GetCounters()
      call check(snapshot,[9_int64,3_int64,0_int64,3_int64,1_int64,  &
        3_int64,3_int64,12_int64,0_int64],'p-s')
!
!     Each of the nine angular cases starts with an empty directional cache.
!     Counts below enumerate the original dependency trees by hand.
!
      expectedVRR = reshape([0_int64,1_int64,2_int64,  &
        1_int64,2_int64,4_int64,2_int64,3_int64,5_int64],[3,3])
      expectedHits = reshape([0_int64,0_int64,1_int64,  &
        0_int64,1_int64,3_int64,1_int64,2_int64,5_int64],[3,3])
      mu = 0.4_real64
      p = 1.7_real64
      xab = 0.3_real64
      xpa = -0.2_real64
      xpb = 0.1_real64
      do j = 0,2
        do i = 0,2
          haveSij = .false.
          sij = 0.0_real64
          call MQC_Integrals_ResetCounters()
          call MQC_Overlap_Primitive_XYZ_OS(i,j,mu,p,xab,xpa,xpb,  &
            sij,haveSij)
          snapshot = MQC_Integrals_GetCounters()
          call check(snapshot,[1_int64,expectedVRR(i,j),0_int64,  &
            0_int64,0_int64,0_int64,0_int64,expectedVRR(i,j)+1_int64,  &
            expectedHits(i,j)],'recurrence case')
        endDo
      endDo
!
!     A cached base entry returns immediately. A cached non-base request still
!     recomputes in this original algorithm, reusing its two dependencies.
!
      call MQC_Integrals_ResetCounters()
      call MQC_Overlap_Primitive_XYZ_OS(0_int64,0_int64,mu,p,  &
        xab,xpa,xpb,sij,haveSij)
      snapshot = MQC_Integrals_GetCounters()
      call check(snapshot,[0_int64,0_int64,0_int64,0_int64,0_int64,  &
        0_int64,0_int64,1_int64,1_int64],'cached fundamental')
      call MQC_Integrals_ResetCounters()
      call MQC_Overlap_Primitive_XYZ_OS(1_int64,1_int64,mu,p,  &
        xab,xpa,xpb,sij,haveSij)
      snapshot = MQC_Integrals_GetCounters()
      call check(snapshot,[0_int64,1_int64,0_int64,0_int64,0_int64,  &
        0_int64,0_int64,1_int64,2_int64],'cached non-base request')
!
!     Two s shells yield three triangular or four full shell-pair calls,
!     excluding construction. Copies do not count as computed shell pairs.
!
      call basis%init(2_int64)
      call basis%addShell(0_int64,center,coefficient,alpha)
      center(1) = 1.0_real64
      call basis%addShell(0_int64,center,coefficient,alpha)
      call MQC_Integrals_ResetCounters()
      block = basisSetOverlapMatrix(basis)
      snapshot = MQC_Integrals_GetCounters()
      call check(snapshot,[9_int64,0_int64,0_int64,3_int64,3_int64,  &
        3_int64,3_int64,9_int64,0_int64],'default triangular matrix scope')
      call MQC_Integrals_ResetCounters()
      block = basisSetOverlapMatrix(basis,useSymmetry=.true.)
      snapshot = MQC_Integrals_GetCounters()
      call check(snapshot,[9_int64,0_int64,0_int64,3_int64,3_int64,  &
        3_int64,3_int64,9_int64,0_int64],'explicit triangular matrix scope')
      call MQC_Integrals_ResetCounters()
      block = basisSetOverlapMatrix(basis,useSymmetry=.false.)
      snapshot = MQC_Integrals_GetCounters()
      call check(snapshot,[12_int64,0_int64,0_int64,4_int64,4_int64,  &
        4_int64,4_int64,12_int64,0_int64],'matrix scope')
!
!     Reporting uses the requested output unit, including disabled status.
!
      open(newunit=unit,status='scratch',action='readwrite')
      call snapshot%print(unit)
      rewind(unit)
      read(unit,'(A)',iostat=ios) line
      if(ios.ne.0) error stop 'Missing counter report.'
      if(enabled) then
        if(index(line,'serial scope').eq.0) error stop 'Missing enabled report.'
        read(unit,'(A)',iostat=ios) line
        if(ios.ne.0) error stop 'Missing fundamental report.'
        if(index(line,'nFundamental: 12').eq.0) error stop 'Wrong report count.'
      else
        if(index(line,'disabled').eq.0) error stop 'Missing disabled report.'
      endIf
      close(unit)
      call MQC_Integrals_ResetCounters()
      snapshot = MQC_Integrals_GetCounters()
      call check(snapshot,[0_int64,0_int64,0_int64,0_int64,0_int64,  &
        0_int64,0_int64,0_int64,0_int64],'final reset')
      write(*,'(1x,A,L1)') 'unitTest13: PASS, counting enabled = ',enabled
      contains

!PROCEDURE check
      subroutine check(value,expected,label)
      implicit none
      type(MQC_IntegralCounters),intent(in)::value
      integer(int64),intent(in)::expected(9)
      character(len=*),intent(in)::label
      integer(int64)::actual(9),target(9)
!
      if(value%enabled.neqv.enabled) error stop 'Incorrect snapshot capability.'
      actual = [value%nFundamental,value%nVRR,value%nHRR,  &
        value%nContraction,value%nShellPairs,value%nPrimitivePairs,  &
        value%nGaussianProducts,value%nRecurrenceCalls,value%nCacheHits]
      target = 0_int64
      if(enabled) target = expected
      if(any(actual.ne.target)) then
        write(*,*) 'FAIL: ',label
        write(*,*) 'actual: ',actual
        write(*,*) 'expected: ',target
        error stop 1
      endIf
      return
      end subroutine check
      end program unitTest13
