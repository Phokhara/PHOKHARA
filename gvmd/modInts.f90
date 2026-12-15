module modInts
 use COLLIER
 implicit none
contains

 subroutine initCollier()
  integer :: Nmax, rmax
  integer :: cache1, cache2,cache3
  integer :: cache4, cache5,cache6

  cache1 = 1
  cache2 = 2
  cache3 = 3
  cache4 = 4
  cache5 = 5 
  cache6 = 6

! Nmax = maximal degree N of N-point function
  Nmax = 5
  rmax = 2
  call Init_cll(Nmax,rmax,"output_cll")

  call AddNewCache_cll(cache1,Nmax)
  call AddNewCache_cll(cache2,Nmax)
  call AddNewCache_cll(cache3,Nmax)
  call AddNewCache_cll(cache4,Nmax)
  call AddNewCache_cll(cache5,Nmax)
  call AddNewCache_cll(cache6,Nmax)

  call SetReqAcc_cll(1d-8)
 end subroutine initCollier 
 include 'intsMM.f90'
 include 'intsMN.f90'
 include 'intsNN.f90'
 include 'intsMMFSR.f90'
 include 'intsMNFSR.f90'
 include 'intsNNFSR.f90'
end module modInts
