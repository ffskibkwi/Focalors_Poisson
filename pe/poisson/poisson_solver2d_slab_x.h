#pragma once

#include "base/pch.h"

#include "base/config.h"
#include "base/domain/domain2d.h"
#include "base/domain/variable2d.h"
#include "poisson_solver2d_base.h"

#include <mpi.h>

class PoissonSolver2DSlabX : public PoissonSolver2DBase
{
public:
    PoissonSolver2DSlabX() {};
    PoissonSolver2DSlabX(int             in_nx,
                         int             in_ny,
                         double          in_hx,
                         double          in_hy,
                         PDEBoundaryType in_boundary_type_xneg,
                         PDEBoundaryType in_boundary_type_xpos,
                         PDEBoundaryType in_boundary_type_yneg,
                         PDEBoundaryType in_boundary_type_ypos,
                         MPI_Comm        in_communicator = MPI_COMM_WORLD);
    PoissonSolver2DSlabX(Domain2DUniform* in_domain,
                         Variable2D*      in_variable,
                         MPI_Comm         in_communicator  = MPI_COMM_WORLD,
                         double           in_diag_off_xneg = 0.0,
                         double           in_diag_off_xpos = 0.0);
    ~PoissonSolver2DSlabX();

    void solve(field2& f) override;

private:
    void init();

    field2 f_hat, f_hat_T, p_hat_T, p_hat;
    double diag_offset_xneg = 0.0;
    double diag_offset_xpos = 0.0;

    std::string domain_name;

    EnvironmentConfig* env_config = nullptr;

    // slab
    MPI_Comm communicator;
    int      mpi_rank, mpi_size;
    int      snx, sny, ny_disp;
    double * buf_slab_x = nullptr, *buf_slab_y = nullptr;
};