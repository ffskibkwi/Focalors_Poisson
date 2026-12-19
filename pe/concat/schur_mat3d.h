#pragma once

#include "base/location_boundary.h"
#include "base/pch.h"

class DomainSolver3D;

class SchurMat3D
{
protected:
    int    bnx; // branch domain nx
    int    bny; // branch domain ny
    int    bnz; // branch domain nz
    int    cn;  // concat interface total n
    field2 value;

    SchurMat3D(int _bnx, int _bny, int _bnz, int _cn, bool alloc_value)
        : bnx(_bnx)
        , bny(_bny)
        , bnz(_bnz)
        , cn(_cn)
    {
        if (alloc_value && _cn > 0)
            value.init(_cn, _cn);
    }

public:
    SchurMat3D(const Domain3DUniform* domain, const int _cn)
        : bnx(domain->get_nx())
        , bny(domain->get_ny())
        , bnz(domain->get_nz())
        , cn(_cn)
        , value(_cn, _cn)
    {}
    virtual ~SchurMat3D() = default;
    int  get_size() const { return cn; }
    void print() { value.print(); }

    virtual void   construct(DomainSolver3D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) = 0;
    virtual field3 operator*(const field3& root)                                                             = 0;

    void set_name(const std::string& name) { value.set_name(name); }
};

// XNegative face: x=0 plane, size = ny * nz
class SchurMat3D_xneg : public SchurMat3D
{
public:
    SchurMat3D_xneg(const Domain3DUniform* domain)
        : SchurMat3D(domain, domain->get_ny() * domain->get_nz())
    {}
    void   construct(DomainSolver3D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) override;
    field3 operator*(const field3& root) override;
};

// XPositive face: x=nx-1 plane, size = ny * nz
class SchurMat3D_xpos : public SchurMat3D
{
public:
    SchurMat3D_xpos(const Domain3DUniform* domain)
        : SchurMat3D(domain, domain->get_ny() * domain->get_nz())
    {}
    void   construct(DomainSolver3D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) override;
    field3 operator*(const field3& root) override;
};

// YNegative face: y=0 plane, size = nx * nz
class SchurMat3D_yneg : public SchurMat3D
{
public:
    SchurMat3D_yneg(const Domain3DUniform* domain)
        : SchurMat3D(domain, domain->get_nx() * domain->get_nz())
    {}
    void   construct(DomainSolver3D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) override;
    field3 operator*(const field3& root) override;
};

// YPositive face: y=ny-1 plane, size = nx * nz
class SchurMat3D_ypos : public SchurMat3D
{
public:
    SchurMat3D_ypos(const Domain3DUniform* domain)
        : SchurMat3D(domain, domain->get_nx() * domain->get_nz())
    {}
    void   construct(DomainSolver3D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) override;
    field3 operator*(const field3& root) override;
};

// ZNegative face: z=0 plane, size = nx * ny
class SchurMat3D_zneg : public SchurMat3D
{
public:
    SchurMat3D_zneg(const Domain3DUniform* domain)
        : SchurMat3D(domain, domain->get_nx() * domain->get_ny())
    {}
    void   construct(DomainSolver3D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) override;
    field3 operator*(const field3& root) override;
};

// ZPositive face: z=nz-1 plane, size = nx * ny
class SchurMat3D_zpos : public SchurMat3D
{
public:
    SchurMat3D_zpos(const Domain3DUniform* domain)
        : SchurMat3D(domain, domain->get_nx() * domain->get_ny())
    {}
    void   construct(DomainSolver3D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) override;
    field3 operator*(const field3& root) override;
};

class SchurMat3D_diag : public SchurMat3D
{
private:
    LocationType loc;
    double       diag_coeff = 0.0;

    static int face_size(const Domain3DUniform* domain, LocationType in_loc)
    {
        if (in_loc == LocationType::XNegative || in_loc == LocationType::XPositive)
            return domain->get_ny() * domain->get_nz();
        if (in_loc == LocationType::YNegative || in_loc == LocationType::YPositive)
            return domain->get_nx() * domain->get_nz();
        return domain->get_nx() * domain->get_ny();
    }

public:
    SchurMat3D_diag(const Domain3DUniform* self_domain, LocationType in_loc, double in_diag_coeff)
        : SchurMat3D(self_domain->get_nx(),
                     self_domain->get_ny(),
                     self_domain->get_nz(),
                     face_size(self_domain, in_loc),
                     false)
        , loc(in_loc)
        , diag_coeff(in_diag_coeff)
    {}
    void   construct(DomainSolver3D* branch_solver, double beta_prod = 1.0, double delta_self = 0.0) override;
    field3 operator*(const field3& root) override;
};