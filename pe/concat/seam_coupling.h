#pragma once

#include "base/domain/domain2d.h"
#include "base/domain/domain3d.h"
#include "base/location_boundary.h"

#include <stdexcept>

struct SeamCoupling
{
    double alpha            = 1.0; // h_n_self / d_face = 2 * h_n_self / (h_n_self + h_n_neighbor)
    double beta             = 1.0; // (hx_self / h_n_self)^2 * alpha (off-diagonal coupling in hx_self^2-scaled eq)
    double delta            = 0.0; // (hx_self / h_n_self)^2 * (1 - alpha) (diagonal offset in hx_self^2-scaled eq)
    double diag_offset_norm = 0.0; // 1 - alpha = (h_n_neighbor - h_n_self) / (h_n_self + h_n_neighbor)
};

inline SeamCoupling compute_seam_coupling(double hx_self, double h_n_self, double h_n_neighbor)
{
    SeamCoupling c;
    const double sigma = (hx_self == h_n_self) ? 1.0 : ((hx_self * hx_self) / (h_n_self * h_n_self));
    if (h_n_self == h_n_neighbor)
    {
        c.alpha            = 1.0;
        c.beta             = sigma;
        c.delta            = 0.0;
        c.diag_offset_norm = 0.0;
    }
    else
    {
        const double sum_h = h_n_self + h_n_neighbor;
        c.alpha            = (2.0 * h_n_self) / sum_h;
        c.diag_offset_norm = (h_n_neighbor - h_n_self) / sum_h;
        c.beta             = sigma * c.alpha;
        c.delta            = sigma * c.diag_offset_norm;
    }
    return c;
}

inline double normal_step_2d(const Domain2DUniform* domain, LocationType loc)
{
    switch (loc)
    {
        case LocationType::XNegative:
        case LocationType::XPositive:
            return domain->get_hx();
        case LocationType::YNegative:
        case LocationType::YPositive:
            return domain->get_hy();
        default:
            throw std::invalid_argument("normal_step_2d: invalid 2D LocationType");
    }
}

inline SeamCoupling compute_seam_coupling_2d(const Domain2DUniform* self_domain,
                                             const Domain2DUniform* neighbor_domain,
                                             LocationType           loc)
{
    return compute_seam_coupling(
        self_domain->get_hx(), normal_step_2d(self_domain, loc), normal_step_2d(neighbor_domain, loc));
}

inline double normal_step_3d(const Domain3DUniform* domain, LocationType loc)
{
    switch (loc)
    {
        case LocationType::XNegative:
        case LocationType::XPositive:
            return domain->get_hx();
        case LocationType::YNegative:
        case LocationType::YPositive:
            return domain->get_hy();
        case LocationType::ZNegative:
        case LocationType::ZPositive:
            return domain->get_hz();
        default:
            throw std::invalid_argument("normal_step_3d: invalid 3D LocationType");
    }
}

inline SeamCoupling compute_seam_coupling_3d(const Domain3DUniform* self_domain,
                                             const Domain3DUniform* neighbor_domain,
                                             LocationType           loc)
{
    return compute_seam_coupling(
        self_domain->get_hx(), normal_step_3d(self_domain, loc), normal_step_3d(neighbor_domain, loc));
}
