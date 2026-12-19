#pragma once

#include "base/location_boundary.h"
#include "base/pch.h"

class DomainSolver2D;

class SchurMat2D
{
protected:
    int    bnx; // branch domain nx
    int    bny; // branch domain ny
    int    cn;  // concat interface total n
    field2 value;

    SchurMat2D(int _bnx, int _bny, int _cn, bool alloc_value)
        : bnx(_bnx)
        , bny(_bny)
        , cn(_cn)
    {
        if (alloc_value && _cn > 0)
            value.init(_cn, _cn);
    }

public:
    SchurMat2D(const Domain2DUniform* domain, const int _cn)
        : bnx(domain->get_nx())
        , bny(domain->get_ny())
        , cn(_cn)
        , value(_cn, _cn)
    {}
    virtual ~SchurMat2D() = default;
    int  get_size() const { return cn; }
    void print() { value.print(); }

    virtual void   construct(DomainSolver2D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) = 0;
    virtual field2 operator*(const field2& root)                                                             = 0;
    virtual void   add_mul(const field2& root, field2& out) const                                            = 0;
    virtual void   add_mul_unit(int i_col, int j_col, field2& out) const                                     = 0;

    void set_name(const std::string& name) { value.set_name(name); }
};

class SchurMat2D_xneg : public SchurMat2D
{
public:
    SchurMat2D_xneg(const Domain2DUniform* domain)
        : SchurMat2D(domain, domain->get_ny())
    {}
    void   construct(DomainSolver2D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) override;
    field2 operator*(const field2& root) override;
    void   add_mul(const field2& root, field2& out) const override;
    void   add_mul_unit(int i_col, int j_col, field2& out) const override;
};

class SchurMat2D_xpos : public SchurMat2D
{
public:
    SchurMat2D_xpos(const Domain2DUniform* domain)
        : SchurMat2D(domain, domain->get_ny())
    {}
    void   construct(DomainSolver2D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) override;
    field2 operator*(const field2& root) override;
    void   add_mul(const field2& root, field2& out) const override;
    void   add_mul_unit(int i_col, int j_col, field2& out) const override;
};

class SchurMat2D_ypos : public SchurMat2D
{
public:
    SchurMat2D_ypos(const Domain2DUniform* domain)
        : SchurMat2D(domain, domain->get_nx())
    {}
    void   construct(DomainSolver2D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) override;
    field2 operator*(const field2& root) override;
    void   add_mul(const field2& root, field2& out) const override;
    void   add_mul_unit(int i_col, int j_col, field2& out) const override;
};

class SchurMat2D_yneg : public SchurMat2D
{
public:
    SchurMat2D_yneg(const Domain2DUniform* domain)
        : SchurMat2D(domain, domain->get_nx())
    {}
    void   construct(DomainSolver2D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) override;
    field2 operator*(const field2& root) override;
    void   add_mul(const field2& root, field2& out) const override;
    void   add_mul_unit(int i_col, int j_col, field2& out) const override;
};

class SchurMat2D_diag : public SchurMat2D
{
private:
    LocationType loc;
    double       diag_coeff = 0.0;

public:
    SchurMat2D_diag(const Domain2DUniform* self_domain, LocationType in_loc, double in_diag_coeff)
        : SchurMat2D(self_domain->get_nx(),
                     self_domain->get_ny(),
                     (in_loc == LocationType::XNegative || in_loc == LocationType::XPositive) ? self_domain->get_ny() :
                                                                                                self_domain->get_nx(),
                     false)
        , loc(in_loc)
        , diag_coeff(in_diag_coeff)
    {}
    void   construct(DomainSolver2D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) override;
    field2 operator*(const field2& root) override;
    void   add_mul(const field2& root, field2& out) const override;
    void   add_mul_unit(int i_col, int j_col, field2& out) const override;
};
