#include "schur_mat2d.h"

#include "domain_solver.h"

void SchurMat2D_xneg::construct(DomainSolver2D* branch_solver)
{
    field2 t_a(bnx, bny);
    for (int i = 0; i < cn; i++)
    {
        t_a.clear();
        t_a(bnx - 1, i) = 1.;
        branch_solver->solve(t_a);
        for (int j = 0; j < cn; j++)
            value(j, i) = t_a(bnx - 1, j);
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

void SchurMat2D_xpos::construct(DomainSolver2D* branch_solver)
{
    field2 t_a(bnx, bny);
    for (int i = 0; i < cn; i++)
    {
        t_a.clear();
        t_a(0, i) = 1.;
        branch_solver->solve(t_a);
        for (int j = 0; j < cn; j++)
            value(j, i) = t_a(0, j);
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

void SchurMat2D_ypos::construct(DomainSolver2D* branch_solver)
{
    field2 t_a(bnx, bny);
    for (int i = 0; i < cn; i++)
    {
        t_a.clear();
        t_a(i, 0) = 1.;
        branch_solver->solve(t_a);
        for (int j = 0; j < cn; j++)
            value(j, i) = t_a(j, 0);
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

void SchurMat2D_yneg::construct(DomainSolver2D* branch_solver)
{
    field2 t_a(bnx, bny);
    for (int i = 0; i < cn; i++)
    {
        t_a.clear();
        t_a(i, bny - 1) = 1.;
        branch_solver->solve(t_a);
        for (int j = 0; j < cn; j++)
            value(j, i) = t_a(j, bny - 1);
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