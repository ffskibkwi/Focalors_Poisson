#include "poisson_solver2d.h"

PoissonSolver2D::PoissonSolver2D(int             in_nx,
                                 int             in_ny,
                                 double          in_hx,
                                 double          in_hy,
                                 PDEBoundaryType in_boundary_type_xneg,
                                 PDEBoundaryType in_boundary_type_xpos,
                                 PDEBoundaryType in_boundary_type_yneg,
                                 PDEBoundaryType in_boundary_type_ypos)
    : PoissonSolver2DBase(in_nx,
                          in_ny,
                          in_hx,
                          in_hy,
                          in_boundary_type_xneg,
                          in_boundary_type_xpos,
                          in_boundary_type_yneg,
                          in_boundary_type_ypos)
{
    init();
}

PoissonSolver2D::PoissonSolver2D(Domain2DUniform* in_domain, Variable2D* in_variable)
    : PoissonSolver2DBase(in_domain->nx,
                          in_domain->ny,
                          in_domain->hx,
                          in_domain->hy,
                          in_variable->boundary_type_map[in_domain][LocationType::XNegative],
                          in_variable->boundary_type_map[in_domain][LocationType::XPositive],
                          in_variable->boundary_type_map[in_domain][LocationType::YNegative],
                          in_variable->boundary_type_map[in_domain][LocationType::YPositive])
    , domain_name(in_domain->name)
{
    init();
}

void PoissonSolver2D::init()
{
    buffer.init(nx, ny, "buffer");

    const bool x_is_periodic =
        (boundary_type_xneg == PDEBoundaryType::Periodic && boundary_type_xpos == PDEBoundaryType::Periodic);
    const bool y_is_periodic =
        (boundary_type_yneg == PDEBoundaryType::Periodic && boundary_type_ypos == PDEBoundaryType::Periodic);

    // Choose the shorter axis for the 1D spectral transform (FFT/DCT/DST) and the longer axis for
    // O(N) tridiagonal chasing. Skip swapping on periodic axes to preserve periodic mode conventions.
    swap_xy = (nx < ny) && !x_is_periodic && !y_is_periodic;

    const bool is_no_Dirichlet = !(isDirLike(boundary_type_xneg) || isDirLike(boundary_type_xpos) ||
                                   isDirLike(boundary_type_yneg) || isDirLike(boundary_type_ypos));
    const bool has_last_vector = true;

    if (!swap_xy)
    {
        rhs_scale = 1.0;
        create_fft(poisson_fft_y, boundary_type_yneg, boundary_type_ypos, nx, ny);

        double* lambda_y = new double[ny];
        x_diag           = new double[ny];

        cal_lambda(lambda_y, ny, 1, ny, boundary_type_yneg, boundary_type_ypos);

        const double ratio_sq = (hx * hx) / (hy * hy);
        for (int j = 0; j < ny; j++)
        {
            x_diag[j] = -2.0 + ratio_sq * (lambda_y[j] - 2.0);
        }
        delete[] lambda_y;

        chasing_method_x = new ChasingMethod2D();
        chasing_method_x->init(ny, nx, x_diag, is_no_Dirichlet, has_last_vector, boundary_type_xneg, boundary_type_xpos);
    }
    else
    {
        // Divide (L_x + (hx/hy)^2 L_y) p = f by (hx/hy)^2 -> (L_y + (hy/hx)^2 L_x) p = (hy/hx)^2 f.
        rhs_scale = (hy * hy) / (hx * hx);
        create_fft(poisson_fft_y, boundary_type_xneg, boundary_type_xpos, ny, nx);

        double* lambda_x = new double[nx];
        x_diag           = new double[nx];

        cal_lambda(lambda_x, nx, 1, nx, boundary_type_xneg, boundary_type_xpos);

        for (int i = 0; i < nx; i++)
        {
            x_diag[i] = -2.0 + rhs_scale * (lambda_x[i] - 2.0);
        }
        delete[] lambda_x;

        chasing_method_x = new ChasingMethod2D();
        chasing_method_x->init(nx, ny, x_diag, is_no_Dirichlet, has_last_vector, boundary_type_yneg, boundary_type_ypos);
    }
}

void PoissonSolver2D::solve(field2& f)
{
    EnvironmentConfig& env_cfg = EnvironmentConfig::Get();

    SCOPE_TIMER("PoissonSolver2D::solve", TimeRecordType::None, env_cfg.track_pe_solve_detail_time);

    if (env_cfg.showCurrentStep)
        std::cout << "[Poisson] solve: start" << std::endl;

    if (!swap_xy)
    {
        buffer.set_size(nx, ny);
        poisson_fft_y->transform(f, buffer);

        buffer.transpose(f);
        buffer.set_size(ny, nx);
        chasing_method_x->chasing(f, buffer);

        buffer.transpose(f);
        buffer.set_size(nx, ny);
        poisson_fft_y->transform_transpose(f, buffer);

        std::swap(f, buffer);
    }
    else
    {
        if (rhs_scale != 1.0)
            f *= rhs_scale;

        // Transpose f (nx x ny) -> buffer (ny x nx) so x (short axis) is contiguous for FFT
        f.transpose(buffer);
        f.set_size(ny, nx);
        poisson_fft_y->transform(buffer, f);

        // Transpose f (ny x nx) -> buffer (nx x ny) so y (long axis) is contiguous for chasing
        f.transpose(buffer);
        f.set_size(nx, ny);
        chasing_method_x->chasing(buffer, f);

        // Transpose f (nx x ny) -> buffer (ny x nx) for inverse FFT along x
        f.transpose(buffer);
        f.set_size(ny, nx);
        poisson_fft_y->transform_transpose(buffer, f);

        // Transpose f (ny x nx) -> buffer (nx x ny) to restore original layout
        f.transpose(buffer);
        std::swap(f, buffer);
    }

    solve_call_count++;
    if (env_cfg.showCurrentStep)
    {
        double s_f = f.sum();
        std::cout << "[Poisson] solve: done, f.sum=" << s_f << std::endl;
    }
}
