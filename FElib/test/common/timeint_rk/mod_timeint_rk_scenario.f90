!-------------------------------------------------------------------------------
!> Scenario runner for the unit test of the RK module (scale_timeint_rk)
!<
#include "scalelib.h"
module mod_timeint_rk_scenario
  use scale_precision
  use scale_timeint_rk, only: &
    timeint_rk, timeint_rk_var

#include "timeint_rk_scenario.inc"

end module mod_timeint_rk_scenario
