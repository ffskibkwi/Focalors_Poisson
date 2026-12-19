#include "gmres_solver2d.h"
#include "seam_coupling.h"

#include <algorithm>
#include <cmath>
#include <limits>

GMRESSolver2D::GMRESSolver2D(Domain2DUniform* in_domain, int in_m, double in_tol, int in_maxIter)
    : domain(in_domain)
    , m(in_m)
    , tol(in_tol)
    , maxIter(in_maxIter)
{
    // 预分配 field2 缓冲与 Krylov 基
    int nx = domain->nx;
    int ny = domain->ny;

    x_buf.init(nx, ny);
    r_buf.init(nx, ny);
    w_buf.init(nx, ny);
    ft_buf.init(nx, ny);
    mul_buf.init(nx, ny);
    afun_buf.init(nx, ny);

    V.resize(m + 1);
    for (int i = 0; i <= m; i++)
        V[i].init(nx, ny);

    H.resize((m + 1) * m, 0.0);
    cs.resize(m, 0.0);
    sn.resize(m, 0.0);
    g.resize(m + 1, 0.0);
    y.resize(m, 0.0);
    resVec.clear();
}

GMRESSolver2D::~GMRESSolver2D()
{
    delete pe_solver;
    for (auto* S : S_params)
        delete S;
}

void GMRESSolver2D::schur_mat_construct(const std::unordered_map<LocationType, Domain2DUniform*>&    adjacency_key,
                                        const std::unordered_map<Domain2DUniform*, DomainSolver2D*>& solver_map,
                                        bool                                                         has_parent_delta,
                                        LocationType                                                 parent_loc,
                                        double                                                       parent_delta)
{
    EnvironmentConfig& env_cfg = EnvironmentConfig::Get();

    if (env_cfg.showCurrentStep)
        std::cout << "[GMRES] Schur construct: start" << std::endl;
    for (auto& [location, neighbour_domain] : adjacency_key)
    {
        // Construct the Schur matrix for each neighbour domain of main domain
        SchurMat2D* current = nullptr;

        DomainSolver2D*    branch_solver = solver_map.at(neighbour_domain);
        const SeamCoupling c_self        = compute_seam_coupling_2d(domain, neighbour_domain, location);
        const SeamCoupling c_nbr         = compute_seam_coupling_2d(neighbour_domain, domain, opposite(location));
        const double       beta_prod     = c_self.beta * c_nbr.beta;
        const double       delta_self    = c_self.delta;

        switch (location)
        {
            case LocationType::XNegative: {
                current = new SchurMat2D_xneg(neighbour_domain);
                current->set_name("S_" + domain->name + "_XNegative_" + neighbour_domain->name);
                current->construct(branch_solver, beta_prod, delta_self);
                S_params.push_back(current);
            }
            break;
            case LocationType::XPositive: {
                current = new SchurMat2D_xpos(neighbour_domain);
                current->set_name("S_" + domain->name + "_XPositive_" + neighbour_domain->name);
                current->construct(branch_solver, beta_prod, delta_self);
                S_params.push_back(current);
            }
            break;
            case LocationType::YPositive: {
                current = new SchurMat2D_ypos(neighbour_domain);
                current->set_name("S_" + domain->name + "_YPositive_" + neighbour_domain->name);
                current->construct(branch_solver, beta_prod, delta_self);
                S_params.push_back(current);
            }
            break;
            case LocationType::YNegative: {
                current = new SchurMat2D_yneg(neighbour_domain);
                current->set_name("S_" + domain->name + "_YNegative_" + neighbour_domain->name);
                current->construct(branch_solver, beta_prod, delta_self);
                S_params.push_back(current);
            }
            break;
            default:
                throw std::invalid_argument("Invalid location type");
        }
    }

    const bool apply_parent_delta = has_parent_delta && (parent_delta != 0.0);
    if (apply_parent_delta)
    {
        S_params.push_back(new SchurMat2D_diag(domain, parent_loc, -parent_delta));
    }

    construct_direct_lu(adjacency_key, apply_parent_delta, parent_loc);

    if (env_cfg.showCurrentStep)
        std::cout << "[GMRES] Schur construct: done" << std::endl;
}

void GMRESSolver2D::lu_solve_inplace(std::vector<double>& rhs) const
{
    const int n = static_cast<int>(iface_coords.size());
    for (int k = 0; k < n; ++k)
    {
        if (lu_piv[k] != k)
            std::swap(rhs[k], rhs[lu_piv[k]]);
    }
    for (int i = 1; i < n; ++i)
    {
        const double* row_i = &lu_mat[static_cast<size_t>(i) * static_cast<size_t>(n)];
        double        sum   = rhs[i];
        for (int j = 0; j < i; ++j)
            sum -= row_i[j] * rhs[j];
        rhs[i] = sum;
    }
    for (int i = n - 1; i >= 0; --i)
    {
        const double* row_i = &lu_mat[static_cast<size_t>(i) * static_cast<size_t>(n)];
        double        sum   = rhs[i];
        for (int j = i + 1; j < n; ++j)
            sum -= row_i[j] * rhs[j];
        rhs[i] = sum / row_i[i];
    }
}

void GMRESSolver2D::construct_direct_lu(const std::unordered_map<LocationType, Domain2DUniform*>& adjacency_key,
                                        bool                                                      has_parent_delta,
                                        LocationType                                              parent_loc)
{
    use_direct_lu           = false;
    direct_lu_cond_est      = 0.0;
    direct_lu_roundtrip_err = 0.0;
    iface_coords.clear();
    lu_mat.clear();
    lu_piv.clear();
    iface_rhs.clear();

    if (pe_solver == nullptr || S_params.empty() || domain == nullptr)
        return;

    constexpr int DIRECT_LU_MAX_IFACE = 1024;

    const int         rnx = domain->nx;
    const int         rny = domain->ny;
    std::vector<char> visited(static_cast<size_t>(rnx) * static_cast<size_t>(rny), 0);

    auto add_point = [&](int i, int j) {
        if (i < 0 || i >= rnx || j < 0 || j >= rny)
            return;
        const size_t idx = static_cast<size_t>(i) * static_cast<size_t>(rny) + static_cast<size_t>(j);
        if (!visited[idx])
        {
            visited[idx] = 1;
            iface_coords.emplace_back(i, j);
        }
    };

    const auto has_face = [&](LocationType loc) -> bool {
        return adjacency_key.find(loc) != adjacency_key.end() || (has_parent_delta && parent_loc == loc);
    };

    // Deterministic order across edges (independent of unordered_map iteration order)
    if (has_face(LocationType::XNegative))
    {
        for (int j = 0; j < rny; ++j)
            add_point(0, j);
    }
    if (has_face(LocationType::XPositive))
    {
        for (int j = 0; j < rny; ++j)
            add_point(rnx - 1, j);
    }
    if (has_face(LocationType::YNegative))
    {
        for (int i = 0; i < rnx; ++i)
            add_point(i, 0);
    }
    if (has_face(LocationType::YPositive))
    {
        for (int i = 0; i < rnx; ++i)
            add_point(i, rny - 1);
    }

    const int n = static_cast<int>(iface_coords.size());
    if (n <= 0 || n > DIRECT_LU_MAX_IFACE)
        return;

    std::vector<double> M_orig(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);

    // Assemble M(r, k) = delta_{r,k} - (A^{-1} S e_k)(i_r, j_r)
    for (int k = 0; k < n; ++k)
    {
        const int ik = iface_coords[k].first;
        const int jk = iface_coords[k].second;

        ft_buf.clear(0.0);
        for (const auto* s : S_params)
            s->add_mul_unit(ik, jk, ft_buf);

        pe_solver->solve(ft_buf);

        for (int r = 0; r < n; ++r)
        {
            const int ir = iface_coords[r].first;
            const int jr = iface_coords[r].second;
            M_orig[static_cast<size_t>(r) * static_cast<size_t>(n) + static_cast<size_t>(k)] =
                (r == k ? 1.0 : 0.0) - ft_buf(ir, jr);
        }
    }

    // Infinity norm of M
    double norm_inf_M = 0.0;
    for (int r = 0; r < n; ++r)
    {
        double        row_sum = 0.0;
        const double* row_r   = &M_orig[static_cast<size_t>(r) * static_cast<size_t>(n)];
        for (int k = 0; k < n; ++k)
            row_sum += std::abs(row_r[k]);
        norm_inf_M = std::max(norm_inf_M, row_sum);
    }
    if (!std::isfinite(norm_inf_M) || norm_inf_M == 0.0)
        return;

    lu_mat = M_orig;
    lu_piv.resize(static_cast<size_t>(n));
    iface_rhs.resize(static_cast<size_t>(n), 0.0);

    // Partial-pivoting Doolittle LU factorization
    double min_piv = std::numeric_limits<double>::infinity();
    double max_piv = 0.0;
    for (int k = 0; k < n; ++k)
    {
        int    piv_row = k;
        double max_val = std::abs(lu_mat[static_cast<size_t>(k) * static_cast<size_t>(n) + static_cast<size_t>(k)]);
        for (int i = k + 1; i < n; ++i)
        {
            const double v =
                std::abs(lu_mat[static_cast<size_t>(i) * static_cast<size_t>(n) + static_cast<size_t>(k)]);
            if (v > max_val)
            {
                max_val = v;
                piv_row = i;
            }
        }
        if (!std::isfinite(max_val) || max_val == 0.0)
        {
            lu_mat.clear();
            lu_piv.clear();
            return;
        }
        lu_piv[k] = piv_row;
        if (piv_row != k)
        {
            double* row_k = &lu_mat[static_cast<size_t>(k) * static_cast<size_t>(n)];
            double* row_p = &lu_mat[static_cast<size_t>(piv_row) * static_cast<size_t>(n)];
            for (int j = 0; j < n; ++j)
                std::swap(row_k[j], row_p[j]);
        }

        const double* row_k    = &lu_mat[static_cast<size_t>(k) * static_cast<size_t>(n)];
        const double  diag     = row_k[k];
        const double  abs_diag = std::abs(diag);
        min_piv                = std::min(min_piv, abs_diag);
        max_piv                = std::max(max_piv, abs_diag);
        if (!std::isfinite(abs_diag) || abs_diag == 0.0)
        {
            lu_mat.clear();
            lu_piv.clear();
            return;
        }

        const double inv_diag = 1.0 / diag;
        for (int i = k + 1; i < n; ++i)
        {
            double*      row_i  = &lu_mat[static_cast<size_t>(i) * static_cast<size_t>(n)];
            const double factor = row_i[k] * inv_diag;
            row_i[k]            = factor;
            for (int j = k + 1; j < n; ++j)
                row_i[j] -= factor * row_k[j];
        }
    }

    // Reject singular / severely ill-conditioned operators (e.g., global pure-Neumann nullspace)
    if (min_piv <= 1.0e-10 * max_piv)
    {
        lu_mat.clear();
        lu_piv.clear();
        return;
    }

    // Deterministic round-trip accuracy check & condition-number lower-bound estimate
    std::vector<double> v_ref(static_cast<size_t>(n));
    std::vector<double> y_probe(static_cast<size_t>(n), 0.0);
    double              v_inf = 0.0;
    for (int k = 0; k < n; ++k)
    {
        v_ref[k] = std::cos(0.73 * static_cast<double>(k) + 0.19) + 0.37 * std::sin(1.31 * static_cast<double>(k));
        v_inf    = std::max(v_inf, std::abs(v_ref[k]));
    }
    for (int r = 0; r < n; ++r)
    {
        const double* row_r = &M_orig[static_cast<size_t>(r) * static_cast<size_t>(n)];
        double        sum   = 0.0;
        for (int k = 0; k < n; ++k)
            sum += row_r[k] * v_ref[k];
        y_probe[r] = sum;
    }
    lu_solve_inplace(y_probe);

    double err_inf = 0.0;
    for (int k = 0; k < n; ++k)
    {
        if (!std::isfinite(y_probe[k]))
        {
            lu_mat.clear();
            lu_piv.clear();
            return;
        }
        err_inf = std::max(err_inf, std::abs(y_probe[k] - v_ref[k]));
    }
    direct_lu_roundtrip_err = err_inf / std::max(v_inf, 1.0e-30);
    if (!std::isfinite(direct_lu_roundtrip_err) || direct_lu_roundtrip_err >= 1.0e-8)
    {
        lu_mat.clear();
        lu_piv.clear();
        return;
    }

    // Estimate ||M^{-1}||_inf via constant & oscillatory unit probes
    double inv_norm_lb = 0.0;
    for (int mode = 0; mode < 3; ++mode)
    {
        for (int k = 0; k < n; ++k)
        {
            if (mode == 0)
                y_probe[k] = 1.0;
            else if (mode == 1)
                y_probe[k] = (k % 2 == 0) ? 1.0 : -1.0;
            else
                y_probe[k] = v_ref[k] / v_inf;
        }
        lu_solve_inplace(y_probe);
        double sol_inf = 0.0;
        for (int k = 0; k < n; ++k)
            sol_inf = std::max(sol_inf, std::abs(y_probe[k]));
        inv_norm_lb = std::max(inv_norm_lb, sol_inf);
    }
    direct_lu_cond_est = norm_inf_M * inv_norm_lb;
    use_direct_lu      = true;
}

field2& GMRESSolver2D::Afun(field2& x)
{
    ft_buf.clear(0.0);
    for (const auto* s : S_params)
        s->add_mul(x, ft_buf);
    pe_solver->solve(ft_buf);

    afun_buf = x; // afun_buf = x - ft_buf（避免新分配）
    afun_buf.add_affine_transform(-1.0, ft_buf, 0.0);
    return afun_buf;
}

void GMRESSolver2D::maybe_print_res() const
{
    EnvironmentConfig& env_cfg = EnvironmentConfig::Get();

    if (env_cfg.showGmresRes)
    {
        std::cout << "GMRES resVec: [";
        for (size_t i = 0; i < resVec.size(); ++i)
        {
            std::cout << resVec[i];
            if (i + 1 < resVec.size())
                std::cout << ", ";
        }
        std::cout << "]" << std::endl;
    }
}

void GMRESSolver2D::solve(field2& b)
{
    EnvironmentConfig& env_cfg = EnvironmentConfig::Get();

    SCOPE_TIMER("GMRESSolver2D::solve", TimeRecordType::None, env_cfg.track_pe_solve_detail_time);

    if (env_cfg.showCurrentStep)
        std::cout << "[GMRES] solve: start" << std::endl;

    // Actually the solver is for the equation (I-{A^-1}S)x={A^-1}b
    pe_solver->solve(b);

    // Exact reduced-interface direct LU fast path
    if (use_direct_lu)
    {
        if (env_cfg.showGmresRes)
            r_buf = b;

        const int n = static_cast<int>(iface_coords.size());
        for (int k = 0; k < n; ++k)
            iface_rhs[k] = b(iface_coords[k].first, iface_coords[k].second);

        lu_solve_inplace(iface_rhs);

        for (int k = 0; k < n; ++k)
            x_buf(iface_coords[k].first, iface_coords[k].second) = iface_rhs[k];

        ft_buf.clear(0.0);
        for (const auto* s : S_params)
            s->add_mul(x_buf, ft_buf);

        pe_solver->solve(ft_buf);

        const int total = b.get_nx() * b.get_ny();
        for (int idx = 0; idx < total; ++idx)
            b.value[idx] += ft_buf.value[idx];

        resVec.clear();
        if (env_cfg.showGmresRes)
        {
            field2& Ax = Afun(b);
            r_buf.add_affine_transform(-1.0, Ax, 0.0);
            resVec.push_back(r_buf.norm());
            maybe_print_res();
        }

        solve_call_count++;
        if (env_cfg.showCurrentStep)
            std::cout << "[GMRES] solve: done (direct LU)" << std::endl;
        return;
    }

    // 每次执行前清空残差历史
    resVec.clear();

    // 初始解 x0：若未设置则默认 x0 = b
    if (x0_override)
        x_buf = *x0_override;
    else
        x_buf = b;

    double beta = 0.0;

    for (int outer = 0; outer < maxIter; outer++)
    {
        {
            // r = b - Afun(x)
            field2& Ax = Afun(x_buf);
            r_buf      = b;
            r_buf.add_affine_transform(-1.0, Ax, 0.0);
            beta = r_buf.norm();
            resVec.push_back(beta);
            if (beta < tol)
            {
                b = x_buf; // 直接覆盖 b
                maybe_print_res();
                return;
            }
        }

        // 重置 H, cs, sn, g
        std::fill(H.begin(), H.end(), 0.0);
        std::fill(cs.begin(), cs.end(), 0.0);
        std::fill(sn.begin(), sn.end(), 0.0);
        std::fill(g.begin(), g.end(), 0.0);

        // V[0] = r / beta
        V[0].clear(0.0);
        V[0].add_affine_transform(1.0 / beta, r_buf, 0.0);
        g[0] = beta;

        int j = 0;
        for (; j < m; j++)
        {
            // w = Afun(V[j])
            {
                field2& AVj = Afun(V[j]);
                w_buf       = AVj;

                // Arnoldi 正交化
                for (int i = 0; i <= j; i++)
                {
                    H[i * m + j] = V[i].dot(w_buf);
                    w_buf.add_affine_transform(-H[i * m + j], V[i], 0.0); // w -= H(i,j)*V[i]
                }

                const double h_j1j = w_buf.norm();
                if (h_j1j < 1e-12)
                    break; // 提前终止

                H[(j + 1) * m + j] = h_j1j;
                V[j + 1].clear(0.0);
                V[j + 1].add_affine_transform(1.0 / h_j1j, w_buf, 0.0);
            }

            // 应用已有的 Givens 旋转到 H 的第 j 列
            for (int i = 0; i < j; i++)
            {
                const double temp  = cs[i] * H[i * m + j] + sn[i] * H[(i + 1) * m + j];
                H[(i + 1) * m + j] = -sn[i] * H[i * m + j] + cs[i] * H[(i + 1) * m + j];
                H[i * m + j]       = temp;
            }

            // 新的 Givens 旋转
            const double h_jj  = H[j * m + j];
            const double h_j1j = H[(j + 1) * m + j];
            const double denom = std::hypot(h_jj, h_j1j);
            cs[j]              = h_jj / denom;
            sn[j]              = h_j1j / denom;

            // 更新 H 和 g
            H[j * m + j]       = cs[j] * H[j * m + j] + sn[j] * H[(j + 1) * m + j];
            H[(j + 1) * m + j] = 0.0;

            const double temp = cs[j] * g[j];
            g[j + 1]          = -sn[j] * g[j];
            g[j]              = temp;

            if (std::abs(g[j + 1]) < tol)
            {
                j++; // 包含当前 j
                break;
            }
        }

        // 回代求解 y（大小 j）
        for (int i = 0; i < m; i++)
            y[i] = 0.0;
        for (int i = j - 1; i >= 0; i--)
        {
            y[i] = g[i];
            for (int k = i + 1; k < j; k++)
                y[i] -= H[i * m + k] * y[k];
            y[i] /= H[i * m + i];
        }

        // 更新解 x = x + V(:,0:j-1)*y
        for (int i = 0; i < j; i++)
            x_buf.add_affine_transform(y[i], V[i], 0.0);
    }

    // 达到最大迭代，返回当前近似解
    b = x_buf;
    maybe_print_res();

    solve_call_count++;

    if (env_cfg.showCurrentStep)
        std::cout << "[GMRES] solve: done" << std::endl;
}