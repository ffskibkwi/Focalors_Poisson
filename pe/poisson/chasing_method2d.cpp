#include "chasing_method2d.h"

void ChasingMethod2D::init(int             nx_in,
                           int             ny_in,
                           double*         _x_diag,
                           bool            _is_no_Dirichlet,
                           bool            _has_last_vector,
                           PDEBoundaryType boundary_type_yneg,
                           PDEBoundaryType boundary_type_ypos,
                           double          start_diag_offset_in,
                           double          end_diag_offset_in)
{
    nx                       = nx_in;
    ny                       = ny_in;
    x_diag                   = _x_diag;
    is_no_Dirichlet          = _is_no_Dirichlet;
    has_last_vector          = _has_last_vector;
    this->boundary_type_yneg = boundary_type_yneg;
    this->boundary_type_ypos = boundary_type_ypos;
    start_diag_offset        = start_diag_offset_in;
    end_diag_offset          = end_diag_offset_in;

    y.init(nx, ny, "y");

    if (boundary_type_yneg == PDEBoundaryType::Periodic && boundary_type_ypos == PDEBoundaryType::Periodic)
    {
        z_1.init(nx, ny, "z_1");
        z_2.init(nx, ny, "z_2");
        c_diri.init(nx, ny - 1, "c_diri");
        y_diri.init(nx, ny, "y_diri");
        for (int i = 0; i < nx; i++)
        {
            chasing_periodic_precompute(x_diag[i], ny, z_1.get_ptr(i), z_2.get_ptr(i), c_diri.get_ptr(i));
        }
    }
    else
    {
        c.init(nx, ny - 1, "c");
        for (int i = 0; i < nx; i++)
        {
            chasing_standard_precompute(
                x_diag[i], ny, c.get_ptr(i), boundary_type_yneg, boundary_type_ypos, start_diag_offset, end_diag_offset);
        }
    }
}

void ChasingMethod2D::chasing(field2& f, field2& p)
{
    if (boundary_type_yneg == PDEBoundaryType::Periodic && boundary_type_ypos == PDEBoundaryType::Periodic)
    {
        OPENMP_PARALLEL_FOR(if (nx * ny >= 32768))
        for (int i = 0; i < nx; i++)
        {
            if (is_no_Dirichlet && has_last_vector && i == (nx - 1))
            {
                chasing_periodic_singular(ny, f.get_ptr(i, 0), p.get_ptr(i, 0));
            }
            else
            {
                chasing_periodic_with_precompute(x_diag[i],
                                                 ny,
                                                 f.get_ptr(i),
                                                 c_diri.get_ptr(i),
                                                 y_diri.get_ptr(i),
                                                 z_1.get_ptr(i),
                                                 z_2.get_ptr(i),
                                                 y.get_ptr(i),
                                                 p.get_ptr(i));
            }
        }
    }
    else
    {
        OPENMP_PARALLEL_FOR(if (nx * ny >= 32768))
        for (int i = 0; i < nx; i++)
        {
            if (is_no_Dirichlet && has_last_vector && i == (nx - 1))
            {
                chasing_standard_singular(ny, f.get_ptr(i), p.get_ptr(i));
            }
            else
            {
                chasing_standard_with_precompute(x_diag[i],
                                                 ny,
                                                 f.get_ptr(i),
                                                 c.get_ptr(i),
                                                 y.get_ptr(i),
                                                 p.get_ptr(i),
                                                 boundary_type_yneg,
                                                 boundary_type_ypos,
                                                 start_diag_offset,
                                                 end_diag_offset);
            }
        }
    }
}
