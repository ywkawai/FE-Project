#include "scalelib.h"
program test_model_framework
  use scale_precision
  use scale_prc
  use scale_io
  use scale

  use scale_element_line
  use scale_localmesh_1d
  use scale_mesh_linedom1d

  use scale_localmeshfield_base, only: LocalMeshField1D
  use scale_meshfield_base, only: MeshField1D
  use mod_atmos_component, only: &
    AtmosComponent
  use scale_unittest_util, only: UNITTEST_init, UNITTEST_final

  implicit none

  type(AtmosComponent) :: atmos
  !------------------------------------------------------------------

  call init()
  call final()

contains
  subroutine init()
    implicit none
    !---------

    call UNITTEST_init( "test_model_framework", conf_fname="test.conf", allow_noconf=.false., &
      use_time=.true. )

    !------
    call atmos%setup()
    call check_fill_zero( atmos%vars%V, "V" )
    call check_fill_zero( atmos%vars%T, "T" )

    return
  end subroutine init

  !> The whole array of a registered field, including the halo, is zero (fill_zero is .true. by default in 1D).
  !! The halo of an array which is not initialized can be zero by chance: use MALLOC_PERTURB_ of glibc to detect it.
  subroutine check_fill_zero( field, name )
    implicit none
    type(MeshField1D), intent(in) :: field
    character(*), intent(in) :: name

    integer :: domID
    !---------

    do domID=1, field%mesh%LOCAL_MESH_NUM
      if ( size(field%local(domID)%val,2) <= field%mesh%lcmesh_list(domID)%Ne ) then
        LOG_ERROR('check_fill_zero',*) 'No halo in ', name
        call PRC_abort
      end if
      if ( .not. all( field%local(domID)%val(:,:) == 0.0_RP ) ) then
        LOG_ERROR('check_fill_zero',*) 'Not filled with zero: ', name, domID
        call PRC_abort
      end if
    end do

    return
  end subroutine check_fill_zero

  subroutine final()
    implicit none
    !------------------

    call atmos%finalize()
    call UNITTEST_final()

    return
  end subroutine final


end program test_model_framework
