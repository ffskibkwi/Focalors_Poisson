#include "concat_solver2d.h"
#include "gmres_solver2d.h"
#include "pe/poisson/poisson_solver2d.h"
#include "seam_coupling.h"

#include <string>

void ConcatPoissonSolver2D::set_parameter(int in_m, double in_tol, int in_maxIter)
{
    const bool parameter_changed = (m != in_m) || (tol != in_tol) || (maxIter != in_maxIter);

    m       = in_m;
    tol     = in_tol;
    maxIter = in_maxIter;

    if (parameter_changed && !solver_map.empty())
        rebuild_solver_map();
}

ConcatPoissonSolver2D::ConcatPoissonSolver2D(Variable2D* in_variable)
    : variable(in_variable)
{
    init_before_constructing_solver(variable);
    construct_solver_map();
}

ConcatPoissonSolver2D::~ConcatPoissonSolver2D()
{
    for (auto& [domain, temp_field] : temp_fields)
        delete temp_field;

    clear_solver_map();
}

void ConcatPoissonSolver2D::clear_solver_map()
{
    for (auto& [domain, solver] : solver_map)
        delete solver;

    solver_map.clear();
}

void ConcatPoissonSolver2D::rebuild_solver_map()
{
    clear_solver_map();
    construct_solver_map();
}

void ConcatPoissonSolver2D::init_before_constructing_solver(Variable2D* _variable)
{
    // geometry double check
    if (_variable->geometry == nullptr)
        throw std::runtime_error("ConcatPoissonSolver2D: _variable->geometry is null");
    if (!_variable->geometry->is_checked)
        _variable->geometry->check();
    if (_variable->geometry->tree_root == nullptr || _variable->geometry->tree_map.empty())
        _variable->geometry->solve_prepare();

    tree_root                 = _variable->geometry->tree_root;
    tree_map                  = _variable->geometry->tree_map;
    parent_map                = _variable->geometry->parent_map;
    field_map                 = _variable->field_map;
    hierarchical_solve_levels = _variable->geometry->hierarchical_solve_levels;
    hierarchical_solve_levels.erase(hierarchical_solve_levels.begin()); // erase tree_root

    // Construct the temp field for each domain
    for (auto& [domain, field] : field_map)
    {
        if (domain != tree_root)
            temp_fields[domain] = new field2(field->get_nx(), field->get_ny(), field->get_name() + "_temp");
    }
}

void ConcatPoissonSolver2D::construct_solver_map_at_domain(Domain2DUniform* domain)
{
    bool         has_parent      = false;
    LocationType parent_loc      = LocationType::XNegative;
    SeamCoupling parent_coupling = {};
    if (const auto pit = parent_map.find(domain); pit != parent_map.end() && pit->second.second != nullptr)
    {
        has_parent      = true;
        parent_loc      = pit->second.first;
        parent_coupling = compute_seam_coupling_2d(domain, pit->second.second, parent_loc);
    }

    if (tree_map[domain].size() > 0)
    {
        solver_map[domain] = new GMRESSolver2D(domain, m, tol, maxIter);
        auto* gmres        = static_cast<GMRESSolver2D*>(solver_map[domain]);
        gmres->set_solver(new PoissonSolver2D(domain, variable));
        gmres->schur_mat_construct(
            tree_map[domain], solver_map, has_parent && (parent_coupling.delta != 0.0), parent_loc, parent_coupling.delta);
    }
    else if (has_parent && parent_coupling.diag_offset_norm != 0.0)
    {
        const auto& bmap          = variable->boundary_type_map[domain];
        const bool  x_is_periodic = (bmap.at(LocationType::XNegative) == PDEBoundaryType::Periodic &&
                                    bmap.at(LocationType::XPositive) == PDEBoundaryType::Periodic);
        const bool  parent_is_y   = (parent_loc == LocationType::YNegative || parent_loc == LocationType::YPositive);

        if (parent_is_y && x_is_periodic)
        {
            solver_map[domain] = new GMRESSolver2D(domain, m, tol, maxIter);
            auto* gmres        = static_cast<GMRESSolver2D*>(solver_map[domain]);
            gmres->set_solver(new PoissonSolver2D(domain, variable));
            const std::unordered_map<LocationType, Domain2DUniform*> empty_adj;
            gmres->schur_mat_construct(empty_adj, solver_map, true, parent_loc, parent_coupling.delta);
        }
        else
        {
            const double off_xneg = (parent_loc == LocationType::XNegative) ? parent_coupling.diag_offset_norm : 0.0;
            const double off_xpos = (parent_loc == LocationType::XPositive) ? parent_coupling.diag_offset_norm : 0.0;
            const double off_yneg = (parent_loc == LocationType::YNegative) ? parent_coupling.diag_offset_norm : 0.0;
            const double off_ypos = (parent_loc == LocationType::YPositive) ? parent_coupling.diag_offset_norm : 0.0;
            solver_map[domain]    = new PoissonSolver2D(domain, variable, off_xneg, off_xpos, off_yneg, off_ypos);
        }
    }
    else
    {
        solver_map[domain] = new PoissonSolver2D(domain, variable);
    }
}

void ConcatPoissonSolver2D::construct_solver_map()
{
    SCOPE_TIMER("[Concat] Schur complement build total = ",
                TimeRecordType::None,
                EnvironmentConfig::Get().track_pe_construct_time);

    for (auto it = hierarchical_solve_levels.rbegin(); it != hierarchical_solve_levels.rend(); ++it)
        for (Domain2DUniform* domain : *it)
            construct_solver_map_at_domain(domain);

    construct_solver_map_at_domain(tree_root);
}

void ConcatPoissonSolver2D::solve()
{
    EnvironmentConfig& env_cfg = EnvironmentConfig::Get();

    SCOPE_TIMER("ConcatPoissonSolver2D::solve", TimeRecordType::None, env_cfg.track_pe_solve_detail_time);

    // Boundary
    boundary_assembly();

    // *hx*hx for each field
    for (auto kv : field_map)
    {
        auto  domain = kv.first;
        auto& f      = *kv.second;
        f *= domain->hx * domain->hx;
    }

    // XPositivehand construction
    for (auto it = hierarchical_solve_levels.rbegin(); it != hierarchical_solve_levels.rend(); ++it)
    {
        auto level = *it;
        for (Domain2DUniform* domain : level)
        {
            (*temp_fields[domain]) = (*field_map[domain]);
            for (auto& [location, child_domain] : tree_map[domain])
            {
                const double neg_beta = -compute_seam_coupling_2d(domain, child_domain, location).beta;
                temp_fields[domain]->bond_add(location, neg_beta, *temp_fields[child_domain]);
                field_map[domain]->bond_add(location, neg_beta, *temp_fields[child_domain]);
            }
        }
        for (Domain2DUniform* domain : level)
        {
            SCOPE_TIMER(env_cfg.pe_solve_total_name, TimeRecordType::Accumulate, false);
            solver_map[domain]->solve(*temp_fields[domain]);
        }
    }

    // Root equation
    for (auto& [location, child_domain] : tree_map[tree_root])
    {
        const double neg_beta = -compute_seam_coupling_2d(tree_root, child_domain, location).beta;
        field_map[tree_root]->bond_add(location, neg_beta, *temp_fields[child_domain]);
    }
    {
        SCOPE_TIMER(env_cfg.pe_solve_total_name, TimeRecordType::Accumulate, false);
        solver_map[tree_root]->solve(*field_map[tree_root]);
    }

    // Branch equations
    for (auto level : hierarchical_solve_levels)
    {
        for (Domain2DUniform* domain : level)
        {
            const LocationType parent_loc = parent_map[domain].first;
            Domain2DUniform*   parent_dom = parent_map[domain].second;
            const double       neg_beta   = -compute_seam_coupling_2d(domain, parent_dom, parent_loc).beta;
            field_map[domain]->bond_add(parent_loc, neg_beta, *field_map[parent_dom]);
        }
        for (Domain2DUniform* domain : level)
        {
            SCOPE_TIMER(env_cfg.pe_solve_total_name, TimeRecordType::Accumulate, false);
            solver_map[domain]->solve(*field_map[domain]);
        }
    }
}

void ConcatPoissonSolver2D::boundary_assembly()
{
    // Apply boundary conditions to all domains in the geometry
    for (auto kv : field_map)
    {
        Domain2DUniform* domain = kv.first;
        field2&          f      = *kv.second;

        auto& var_value_map = variable->buffer_map[domain];
        auto& var_type_map  = variable->boundary_type_map[domain];

        int    nx = domain->get_nx();
        int    ny = domain->get_ny();
        double hx = domain->get_hx();
        double hy = domain->get_hy();

        PDEBoundaryType boundary_type_xneg = var_type_map[LocationType::XNegative];
        PDEBoundaryType boundary_type_xpos = var_type_map[LocationType::XPositive];
        PDEBoundaryType boundary_type_yneg = var_type_map[LocationType::YNegative];
        PDEBoundaryType boundary_type_ypos = var_type_map[LocationType::YPositive];

        if (boundary_type_xneg == PDEBoundaryType::Dirichlet)
        {
            double* boundary_value = var_value_map[LocationType::XNegative];
            f.xneg_bond_add(-1.0 / hx / hx, boundary_value);
        }
        if (boundary_type_xpos == PDEBoundaryType::Dirichlet)
        {
            double* boundary_value = var_value_map[LocationType::XPositive];
            f.xpos_bond_add(-1.0 / hx / hx, boundary_value);
        }

        if (boundary_type_yneg == PDEBoundaryType::Dirichlet)
        {
            double* boundary_value = var_value_map[LocationType::YNegative];
            f.yneg_bond_add(-1.0 / hy / hy, boundary_value);
        }
        if (boundary_type_ypos == PDEBoundaryType::Dirichlet)
        {
            double* boundary_value = var_value_map[LocationType::YPositive];
            f.up_bond_add(-1.0 / hy / hy, boundary_value);
        }

        if (boundary_type_xneg == PDEBoundaryType::Neumann)
        {
            double* boundary_value = var_value_map[LocationType::XNegative];
            f.xneg_bond_add(1.0 / hx, boundary_value);
        }
        if (boundary_type_xpos == PDEBoundaryType::Neumann)
        {
            double* boundary_value = var_value_map[LocationType::XPositive];
            f.xpos_bond_add(-1.0 / hx, boundary_value);
        }
        if (boundary_type_yneg == PDEBoundaryType::Neumann)
        {
            double* boundary_value = var_value_map[LocationType::YNegative];
            f.yneg_bond_add(1.0 / hy, boundary_value);
        }
        if (boundary_type_ypos == PDEBoundaryType::Neumann)
        {
            double* boundary_value = var_value_map[LocationType::YPositive];
            f.up_bond_add(-1.0 / hy, boundary_value);
        }
    }
}
