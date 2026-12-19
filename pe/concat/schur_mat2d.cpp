#include "schur_mat2d.h"

#include "domain_solver.h"

void SchurMat2D_xneg::construct(DomainSolver2D* branch_solver, double beta_prod, double delta_self)
{
    field2 t_a(bnx, bny);
    for (int i = 0; i < cn; i++)
    {
        t_a.clear();
        t_a(bnx - 1, i) = 1.;
        branch_solver->solve(t_a);
        if (beta_prod == 1.0 && delta_self == 0.0)
        {
            for (int j = 0; j < cn; j++)
                value(j, i) = t_a(bnx - 1, j);
        }
        else
        {
            for (int j = 0; j < cn; j++)
                value(j, i) = beta_prod * t_a(bnx - 1, j) - ((j == i) ? delta_self : 0.0);
        }
    }
}

field2 SchurMat2D_xneg::operator*(const field2& root)
{
    int rnx = root.get_nx();
    int rny = root.get_ny();

    field2 R(rnx, rny);
    add_mul(root, R);
    return R;
}

void SchurMat2D_xneg::add_mul(const field2& root, field2& out) const
{
    OPENMP_PARALLEL_FOR(if (cn >= 512))
    for (int i = 0; i < cn; i++)
    {
        double sum = 0.0;
        for (int j = 0; j < cn; j++)
            sum += root(0, j) * value(i, j);
        out(0, i) += sum;
    }
}

void SchurMat2D_xneg::add_mul_unit(int i_col, int j_col, field2& out) const
{
    if (i_col != 0 || j_col < 0 || j_col >= cn)
        return;
    for (int i = 0; i < cn; i++)
        out(0, i) += value(i, j_col);
}

void SchurMat2D_xpos::construct(DomainSolver2D* branch_solver, double beta_prod, double delta_self)
{
    field2 t_a(bnx, bny);
    for (int i = 0; i < cn; i++)
    {
        t_a.clear();
        t_a(0, i) = 1.;
        branch_solver->solve(t_a);
        if (beta_prod == 1.0 && delta_self == 0.0)
        {
            for (int j = 0; j < cn; j++)
                value(j, i) = t_a(0, j);
        }
        else
        {
            for (int j = 0; j < cn; j++)
                value(j, i) = beta_prod * t_a(0, j) - ((j == i) ? delta_self : 0.0);
        }
    }
}

field2 SchurMat2D_xpos::operator*(const field2& root)
{
    int rnx = root.get_nx();
    int rny = root.get_ny();

    field2 R(rnx, rny);
    add_mul(root, R);
    return R;
}

void SchurMat2D_xpos::add_mul(const field2& root, field2& out) const
{
    const int rnx = root.get_nx();

    OPENMP_PARALLEL_FOR(if (cn >= 512))
    for (int i = 0; i < cn; i++)
    {
        double sum = 0.0;
        for (int j = 0; j < cn; j++)
            sum += root(rnx - 1, j) * value(i, j);
        out(rnx - 1, i) += sum;
    }
}

void SchurMat2D_xpos::add_mul_unit(int i_col, int j_col, field2& out) const
{
    const int rnx = out.get_nx();
    if (i_col != rnx - 1 || j_col < 0 || j_col >= cn)
        return;
    for (int i = 0; i < cn; i++)
        out(rnx - 1, i) += value(i, j_col);
}

void SchurMat2D_ypos::construct(DomainSolver2D* branch_solver, double beta_prod, double delta_self)
{
    field2 t_a(bnx, bny);
    for (int i = 0; i < cn; i++)
    {
        t_a.clear();
        t_a(i, 0) = 1.;
        branch_solver->solve(t_a);
        if (beta_prod == 1.0 && delta_self == 0.0)
        {
            for (int j = 0; j < cn; j++)
                value(j, i) = t_a(j, 0);
        }
        else
        {
            for (int j = 0; j < cn; j++)
                value(j, i) = beta_prod * t_a(j, 0) - ((j == i) ? delta_self : 0.0);
        }
    }
}

field2 SchurMat2D_ypos::operator*(const field2& root)
{
    int rnx = root.get_nx();
    int rny = root.get_ny();

    field2 R(rnx, rny);
    add_mul(root, R);
    return R;
}

void SchurMat2D_ypos::add_mul(const field2& root, field2& out) const
{
    const int rny = root.get_ny();

    OPENMP_PARALLEL_FOR(if (cn >= 512))
    for (int i = 0; i < cn; i++)
    {
        double sum = 0.0;
        for (int j = 0; j < cn; j++)
            sum += root(j, rny - 1) * value(i, j);
        out(i, rny - 1) += sum;
    }
}

void SchurMat2D_ypos::add_mul_unit(int i_col, int j_col, field2& out) const
{
    const int rny = out.get_ny();
    if (j_col != rny - 1 || i_col < 0 || i_col >= cn)
        return;
    for (int i = 0; i < cn; i++)
        out(i, rny - 1) += value(i, i_col);
}

void SchurMat2D_yneg::construct(DomainSolver2D* branch_solver, double beta_prod, double delta_self)
{
    field2 t_a(bnx, bny);
    for (int i = 0; i < cn; i++)
    {
        t_a.clear();
        t_a(i, bny - 1) = 1.;
        branch_solver->solve(t_a);
        if (beta_prod == 1.0 && delta_self == 0.0)
        {
            for (int j = 0; j < cn; j++)
                value(j, i) = t_a(j, bny - 1);
        }
        else
        {
            for (int j = 0; j < cn; j++)
                value(j, i) = beta_prod * t_a(j, bny - 1) - ((j == i) ? delta_self : 0.0);
        }
    }
}

field2 SchurMat2D_yneg::operator*(const field2& root)
{
    int rnx = root.get_nx();
    int rny = root.get_ny();

    field2 R(rnx, rny);
    add_mul(root, R);
    return R;
}

void SchurMat2D_yneg::add_mul(const field2& root, field2& out) const
{
    OPENMP_PARALLEL_FOR(if (cn >= 512))
    for (int i = 0; i < cn; i++)
    {
        double sum = 0.0;
        for (int j = 0; j < cn; j++)
            sum += root(j, 0) * value(i, j);
        out(i, 0) += sum;
    }
}

void SchurMat2D_yneg::add_mul_unit(int i_col, int j_col, field2& out) const
{
    if (j_col != 0 || i_col < 0 || i_col >= cn)
        return;
    for (int i = 0; i < cn; i++)
        out(i, 0) += value(i, i_col);
}

void SchurMat2D_diag::construct(DomainSolver2D* branch_solver, double beta_prod, double delta_self)
{
    (void)branch_solver;
    (void)beta_prod;
    (void)delta_self;
}

field2 SchurMat2D_diag::operator*(const field2& root)
{
    field2 R(root.get_nx(), root.get_ny());
    add_mul(root, R);
    return R;
}

void SchurMat2D_diag::add_mul(const field2& root, field2& out) const
{
    switch (loc)
    {
        case LocationType::XNegative:
            for (int j = 0; j < cn; ++j)
                out(0, j) += diag_coeff * root(0, j);
            break;
        case LocationType::XPositive: {
            const int rnx = root.get_nx();
            for (int j = 0; j < cn; ++j)
                out(rnx - 1, j) += diag_coeff * root(rnx - 1, j);
            break;
        }
        case LocationType::YNegative:
            for (int i = 0; i < cn; ++i)
                out(i, 0) += diag_coeff * root(i, 0);
            break;
        case LocationType::YPositive: {
            const int rny = root.get_ny();
            for (int i = 0; i < cn; ++i)
                out(i, rny - 1) += diag_coeff * root(i, rny - 1);
            break;
        }
        default:
            throw std::invalid_argument("SchurMat2D_diag::add_mul: invalid location type");
    }
}

void SchurMat2D_diag::add_mul_unit(int i_col, int j_col, field2& out) const
{
    switch (loc)
    {
        case LocationType::XNegative:
            if (i_col == 0 && j_col >= 0 && j_col < cn)
                out(0, j_col) += diag_coeff;
            break;
        case LocationType::XPositive: {
            const int rnx = out.get_nx();
            if (i_col == rnx - 1 && j_col >= 0 && j_col < cn)
                out(rnx - 1, j_col) += diag_coeff;
            break;
        }
        case LocationType::YNegative:
            if (j_col == 0 && i_col >= 0 && i_col < cn)
                out(i_col, 0) += diag_coeff;
            break;
        case LocationType::YPositive: {
            const int rny = out.get_ny();
            if (j_col == rny - 1 && i_col >= 0 && i_col < cn)
                out(i_col, rny - 1) += diag_coeff;
            break;
        }
        default:
            throw std::invalid_argument("SchurMat2D_diag::add_mul_unit: invalid location type");
    }
}