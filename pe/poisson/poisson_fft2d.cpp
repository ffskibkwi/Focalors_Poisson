#include "poisson_fft2d.h"

#include <algorithm>
#include <cstring>
#ifdef HYBRID
#    include <omp.h>
#endif

namespace
{
    inline int current_omp_max_threads()
    {
#ifdef HYBRID
        return std::max(1, omp_get_max_threads());
#else
        return 1;
#endif
    }

    inline int current_omp_thread_num()
    {
#ifdef HYBRID
        return omp_get_thread_num();
#else
        return 0;
#endif
    }

    void free_aligned_slots(double**& bufs, int count)
    {
        if (bufs)
        {
            for (int t = 0; t < count; ++t)
                fftw_free(bufs[t]);
            delete[] bufs;
            bufs = nullptr;
        }
    }

    void grow_aligned_slots(double**& in_bufs, double**& out_bufs, int& num_slots, int required_slots, int len)
    {
        if (required_slots <= num_slots)
            return;
        double** new_in  = new double*[required_slots];
        double** new_out = new double*[required_slots];
        for (int t = 0; t < num_slots; ++t)
        {
            new_in[t]  = in_bufs[t];
            new_out[t] = out_bufs[t];
        }
        for (int t = num_slots; t < required_slots; ++t)
        {
            const size_t bytes = static_cast<size_t>(len) * sizeof(double);
            new_in[t]          = static_cast<double*>(fftw_malloc(bytes));
            new_out[t]         = static_cast<double*>(fftw_malloc(bytes));
            std::memset(new_in[t], 0, bytes);
            std::memset(new_out[t], 0, bytes);
        }
        delete[] in_bufs;
        delete[] out_bufs;
        in_bufs   = new_in;
        out_bufs  = new_out;
        num_slots = required_slots;
    }
    bool is_smooth_fft_length(int n)
    {
        if (n <= 1)
            return true;
        for (int p : {2, 3, 5, 7})
        {
            while (n % p == 0)
                n /= p;
        }
        return n == 1;
    }

    void free_aligned_complex_slots(fftw_complex**& bufs, int count)
    {
        if (bufs)
        {
            for (int t = 0; t < count; ++t)
                fftw_free(bufs[t]);
            delete[] bufs;
            bufs = nullptr;
        }
    }
} // namespace

// === Dirichlet-Dirichlet (Native FFTW RODFT00 when ny+1 is smooth; per-thread aligned r2c fallback otherwise) ===
PoissonFFT2D_DD::~PoissonFFT2D_DD()
{
    if (plan) fftw_destroy_plan(plan);
    free_aligned_slots(in_bufs, num_slots);
    free_aligned_slots(out_bufs, num_slots);
    free_aligned_complex_slots(cpx_bufs, num_slots);
    num_slots = 0;
}

void PoissonFFT2D_DD::ensure_scratch_slots(int required_slots)
{
    if (use_r2r)
    {
        grow_aligned_slots(in_bufs, out_bufs, num_slots, required_slots, ny);
        return;
    }
    if (required_slots <= num_slots)
        return;

    const int       r2c_len = 2 * ny + 2;
    const int       cpx_len = ny + 2;
    double**        new_in  = new double*[required_slots];
    fftw_complex**  new_cpx = new fftw_complex*[required_slots];
    for (int t = 0; t < num_slots; ++t)
    {
        new_in[t]  = in_bufs[t];
        new_cpx[t] = cpx_bufs[t];
    }
    for (int t = num_slots; t < required_slots; ++t)
    {
        const size_t in_bytes  = static_cast<size_t>(r2c_len) * sizeof(double);
        const size_t cpx_bytes = static_cast<size_t>(cpx_len) * sizeof(fftw_complex);
        new_in[t]              = static_cast<double*>(fftw_malloc(in_bytes));
        new_cpx[t]             = static_cast<fftw_complex*>(fftw_malloc(cpx_bytes));
        std::memset(new_in[t], 0, in_bytes);
        std::memset(new_cpx[t], 0, cpx_bytes);
    }
    delete[] in_bufs;
    delete[] cpx_bufs;
    in_bufs   = new_in;
    cpx_bufs  = new_cpx;
    num_slots = required_slots;
}

void PoissonFFT2D_DD::init(int in_nx, int in_ny)
{
    nx = in_nx; ny = in_ny;
    sqr_2_N1      = std::sqrt(2.0 / (1.0 + ny));
    half_sqr_2_N1 = 0.5 * sqr_2_N1;
    use_r2r       = is_smooth_fft_length(ny + 1);

    ensure_scratch_slots(current_omp_max_threads());
    if (use_r2r)
        plan = fftw_plan_r2r_1d(ny, in_bufs[0], out_bufs[0], FFTW_RODFT00, FFTW_MEASURE);
    else
        plan = fftw_plan_dft_r2c_1d(2 * ny + 2, in_bufs[0], cpx_bufs[0], FFTW_MEASURE);
}

void PoissonFFT2D_DD::transform(const field2& f, field2& f_hat)
{
    ensure_scratch_slots(current_omp_max_threads());
    const size_t row_bytes = static_cast<size_t>(ny) * sizeof(double);

    if (use_r2r)
    {
        OPENMP_PARALLEL_FOR(if (nx >= 32 && nx * ny >= 4096))
        for (int i = 0; i < nx; i++)
        {
            const int tid = current_omp_thread_num();
            double*   in  = in_bufs[tid];
            double*   out = out_bufs[tid];
            std::memcpy(in, f.get_ptr(i), row_bytes);
            fftw_execute_r2r(plan, in, out);
            double* dst = f_hat.get_ptr(i);
            for (int j = 0; j < ny; j++)
                dst[j] = half_sqr_2_N1 * out[j];
        }
    }
    else
    {
        OPENMP_PARALLEL_FOR(if (nx >= 32 && nx * ny >= 4096))
        for (int i = 0; i < nx; i++)
        {
            const int     tid = current_omp_thread_num();
            double*       in  = in_bufs[tid];
            fftw_complex* out = cpx_bufs[tid];
            in[0]             = 0.0;
            std::memcpy(in + 1, f.get_ptr(i), row_bytes);
            std::memset(in + ny + 1, 0, static_cast<size_t>(ny + 1) * sizeof(double));
            fftw_execute_dft_r2c(plan, in, out);
            double* dst = f_hat.get_ptr(i);
            for (int j = 0; j < ny; j++)
                dst[j] = -sqr_2_N1 * out[j + 1][1];
        }
    }
}

void PoissonFFT2D_DD::transform_transpose(const field2& p_hat, field2& p)
{
    // DST-I is symmetric orthogonal, so inverse equals forward.
    transform(p_hat, p);
}

// === Neumann-Neumann (Native FFTW REDFT10 / REDFT01: DCT-II / IDCT-II) ===
PoissonFFT2D_NN::~PoissonFFT2D_NN()
{
    if (plan_fwd) fftw_destroy_plan(plan_fwd);
    if (plan_bwd) fftw_destroy_plan(plan_bwd);
    free_aligned_slots(in_bufs, num_slots);
    free_aligned_slots(out_bufs, num_slots);
    num_slots = 0;
}

void PoissonFFT2D_NN::ensure_scratch_slots(int required_slots)
{
    grow_aligned_slots(in_bufs, out_bufs, num_slots, required_slots, ny);
}

void PoissonFFT2D_NN::init(int in_nx, int in_ny)
{
    nx = in_nx; ny = in_ny;

    half_sqr_2_n = 0.5 * std::sqrt(2.0 / ny);
    half_sqr_n   = 0.5 * std::sqrt(1.0 / ny);
    sqr_n        = std::sqrt(1.0 / ny);

    ensure_scratch_slots(current_omp_max_threads());
    plan_fwd = fftw_plan_r2r_1d(ny, in_bufs[0], out_bufs[0], FFTW_REDFT10, FFTW_MEASURE);
    plan_bwd = fftw_plan_r2r_1d(ny, in_bufs[0], out_bufs[0], FFTW_REDFT01, FFTW_MEASURE);
}

void PoissonFFT2D_NN::transform(const field2& f, field2& f_hat)
{
    ensure_scratch_slots(current_omp_max_threads());
    const size_t row_bytes = static_cast<size_t>(ny) * sizeof(double);

    OPENMP_PARALLEL_FOR(if (nx * ny >= 32768))
    for (int i = 0; i < nx; i++)
    {
        const int tid = current_omp_thread_num();
        double*   in  = in_bufs[tid];
        double*   out = out_bufs[tid];
        std::memcpy(in, f.get_ptr(i), row_bytes);
        fftw_execute_r2r(plan_fwd, in, out);
        double* dst = f_hat.get_ptr(i);
        for (int j = 0; j < ny - 1; j++)
            dst[j] = half_sqr_2_n * out[ny - 1 - j];
        dst[ny - 1] = half_sqr_n * out[0];
    }
}

void PoissonFFT2D_NN::transform_transpose(const field2& p_hat, field2& p)
{
    ensure_scratch_slots(current_omp_max_threads());
    const size_t row_bytes = static_cast<size_t>(ny) * sizeof(double);

    OPENMP_PARALLEL_FOR(if (nx * ny >= 32768))
    for (int i = 0; i < nx; i++)
    {
        const int     tid = current_omp_thread_num();
        double*       in  = in_bufs[tid];
        double*       out = out_bufs[tid];
        const double* src = p_hat.get_ptr(i);
        in[0]             = sqr_n * src[ny - 1];
        for (int m = 1; m < ny; m++)
            in[m] = half_sqr_2_n * src[ny - 1 - m];
        fftw_execute_r2r(plan_bwd, in, out);
        std::memcpy(p.get_ptr(i), out, row_bytes);
    }
}

// === Neumann-Dirichlet ===
PoissonFFT2D_ND::~PoissonFFT2D_ND()
{
    if (plan) fftw_destroy_plan(plan);
    delete[] cos_2nipi_2np1;
    delete[] sin_2nipi_2np1;
    if (ex_vec)
    {
        for (int i = 0; i < nx; ++i) delete[] ex_vec[i];
        delete[] ex_vec;
    }
    if (fft_result)
    {
        for (int i = 0; i < nx; ++i) delete[] fft_result[i];
        delete[] fft_result;
    }
}

void PoissonFFT2D_ND::init(int in_nx, int in_ny)
{
    nx = in_nx; ny = in_ny;

    sqr_4_2np1 = std::sqrt(4. / (2. * ny + 1.));

    cos_2nipi_2np1 = new double[ny];
    sin_2nipi_2np1 = new double[ny];
    for (int j = 0; j < ny; j++)
    {
        cos_2nipi_2np1[j] = std::cos(2. * ny * pi * (j + 1.) / (2. * ny + 1.));
        sin_2nipi_2np1[j] = std::sin(2. * ny * pi * (j + 1.) / (2. * ny + 1.));
    }

    ex_vec = new double*[nx];
    for (int i = 0; i < nx; i++)
    {
        ex_vec[i] = new double[2 * ny + 1];
        for (int j = 0; j < 2 * ny + 1; j++) ex_vec[i][j] = 0.;
    }

    fft_result = new fftw_complex*[nx];
    for (int i = 0; i < nx; i++) fft_result[i] = new fftw_complex[ny + 1];

    plan = fftw_plan_dft_r2c_1d(2 * ny + 1, ex_vec[0], fft_result[0], FFTW_MEASURE);
}

void PoissonFFT2D_ND::transform(const field2& f, field2& f_hat)
{
    OPENMP_PARALLEL_FOR(if (nx * ny >= 32768))
    for (int i = 0; i < nx; i++)
    {
        for (int j = 0; j < ny; j++) ex_vec[i][j + 1] = (j % 2 == 0 ? -1 : 1) * sqr_4_2np1 * f(i, j);
        fftw_execute_dft_r2c(plan, ex_vec[i], fft_result[i]);
        for (int j = 0; j < ny; j++)
            f_hat(i, j) = sin_2nipi_2np1[j] * fft_result[i][j + 1][0] - cos_2nipi_2np1[j] * fft_result[i][j + 1][1];
    }
}

void PoissonFFT2D_ND::transform_transpose(const field2& p_hat, field2& p)
{
    OPENMP_PARALLEL_FOR(if (nx * ny >= 32768))
    for (int i = 0; i < nx; i++)
    {
        for (int j = 0; j < ny; j++) ex_vec[i][j + 1] = sqr_4_2np1 * sin_2nipi_2np1[j] * p_hat(i, j);
        fftw_execute_dft_r2c(plan, ex_vec[i], fft_result[i]);
        for (int j = 0; j < ny; j++) p(i, j) = fft_result[i][j + 1][0];
        for (int j = 0; j < ny; j++) ex_vec[i][j + 1] = sqr_4_2np1 * cos_2nipi_2np1[j] * p_hat(i, j);
        fftw_execute_dft_r2c(plan, ex_vec[i], fft_result[i]);
        for (int j = 0; j < ny; j++) p(i, j) -= fft_result[i][j + 1][1];
        for (int j = 0; j < ny; j++) p(i, j) = (j % 2 == 0 ? -1 : 1) * p(i, j);
    }
}

// === Dirichlet-Neumann ===
PoissonFFT2D_DN::~PoissonFFT2D_DN()
{
    if (plan) fftw_destroy_plan(plan);
    if (ex_vec)
    {
        for (int i = 0; i < nx; ++i) delete[] ex_vec[i];
        delete[] ex_vec;
    }
    if (fft_result)
    {
        for (int i = 0; i < nx; ++i) delete[] fft_result[i];
        delete[] fft_result;
    }
}

void PoissonFFT2D_DN::init(int in_nx, int in_ny)
{
    nx = in_nx; ny = in_ny;

    sqr_4_2np1 = std::sqrt(4. / (2. * ny + 1.));

    ex_vec = new double*[nx];
    for (int i = 0; i < nx; i++)
    {
        ex_vec[i] = new double[2 * ny + 1];
        for (int j = 0; j < 2 * ny + 1; j++) ex_vec[i][j] = 0.;
    }

    fft_result = new fftw_complex*[nx];
    for (int i = 0; i < nx; i++) fft_result[i] = new fftw_complex[ny + 1];

    plan = fftw_plan_dft_r2c_1d(2 * ny + 1, ex_vec[0], fft_result[0], FFTW_MEASURE);
}

void PoissonFFT2D_DN::transform(const field2& f, field2& f_hat)
{
    OPENMP_PARALLEL_FOR(if (nx * ny >= 32768))
    for (int i = 0; i < nx; i++)
    {
        for (int j = 0; j < ny; j++) ex_vec[i][j + 1] = (j % 2 == 0 ? -1 : 1) * sqr_4_2np1 * f(i, j);
        fftw_execute_dft_r2c(plan, ex_vec[i], fft_result[i]);
        for (int j = 0; j < ny; j++) f_hat(i, j) = (j % 2 == 0 ? 1 : -1) * fft_result[i][j + 1][1];
    }
}

void PoissonFFT2D_DN::transform_transpose(const field2& p_hat, field2& p)
{
    OPENMP_PARALLEL_FOR(if (nx * ny >= 32768))
    for (int i = 0; i < nx; i++)
    {
        for (int j = 0; j < ny; j++) ex_vec[i][j + 1] = (j % 2 == 0 ? -1 : 1) * sqr_4_2np1 * p_hat(i, j);
        fftw_execute_dft_r2c(plan, ex_vec[i], fft_result[i]);
        for (int j = 0; j < ny; j++) p(i, j) = (j % 2 == 0 ? 1 : -1) * fft_result[i][j + 1][1];
    }
}

// === Periodic-Periodic ===
PoissonFFT2D_PP::~PoissonFFT2D_PP()
{
    delete[] cos_ipi_ny;
    delete[] sin_ipi_ny;

    if (plan_y_cos_odd) fftw_destroy_plan(plan_y_cos_odd);
    if (plan_y_sin_odd) fftw_destroy_plan(plan_y_sin_odd);
    if (plan_y_cos_even) fftw_destroy_plan(plan_y_cos_even);
    if (plan_y_sin_even) fftw_destroy_plan(plan_y_sin_even);
    if (plan_y_cos) fftw_destroy_plan(plan_y_cos);
    if (plan_y_sin) fftw_destroy_plan(plan_y_sin);

    if (ex_vector_y_sin_even)
    {
        for (int i = 0; i < nx; i++)
        {
            delete[] ex_vector_y_sin_even[i];
            delete[] ex_vector_y_cos_even[i];
            delete[] ex_vector_y_sin_odd[i];
            delete[] ex_vector_y_cos_odd[i];
            delete[] fc_y[i];
            delete[] fs_y[i];
            delete[] fft_result_y_sin_even[i];
            delete[] fft_result_y_cos_even[i];
            delete[] fft_result_y_sin_odd[i];
            delete[] fft_result_y_cos_odd[i];
        }
        delete[] ex_vector_y_sin_even;
        delete[] ex_vector_y_cos_even;
        delete[] ex_vector_y_sin_odd;
        delete[] ex_vector_y_cos_odd;
        delete[] fc_y;
        delete[] fs_y;
        delete[] fft_result_y_sin_even;
        delete[] fft_result_y_cos_even;
        delete[] fft_result_y_sin_odd;
        delete[] fft_result_y_cos_odd;
    }

    if (ex_vector_y_sin)
    {
        for (int i = 0; i < nx; i++)
        {
            delete[] ex_vector_y_sin[i];
            delete[] ex_vector_y_cos[i];
            delete[] tc_y[i];
            delete[] ts_y[i];
            delete[] fft_result_y_sin[i];
            delete[] fft_result_y_cos[i];
        }
        delete[] ex_vector_y_sin;
        delete[] ex_vector_y_cos;
        delete[] tc_y;
        delete[] ts_y;
        delete[] fft_result_y_sin;
        delete[] fft_result_y_cos;
    }
}

void PoissonFFT2D_PP::init(int in_nx, int in_ny)
{
    nx = in_nx; ny = in_ny;

    ex_vector_y_sin  = new double*[nx];
    ex_vector_y_cos  = new double*[nx];
    tc_y             = new double*[nx];
    ts_y             = new double*[nx];
    fft_result_y_sin = new fftw_complex*[nx];
    fft_result_y_cos = new fftw_complex*[nx];
    for (int i = 0; i < nx; i++)
    {
        ex_vector_y_sin[i]  = new double[ny];
        ex_vector_y_cos[i]  = new double[ny];
        tc_y[i]             = new double[ny];
        ts_y[i]             = new double[ny];
        fft_result_y_sin[i] = new fftw_complex[ny / 2 + 1];
        fft_result_y_cos[i] = new fftw_complex[ny / 2 + 1];
        for (int j = 0; j < ny; j++)
        {
            ex_vector_y_sin[i][j]  = 0.0;
            ex_vector_y_cos[i][j]  = 0.0;
            tc_y[i][j]             = 0.0;
            ts_y[i][j]             = 0.0;
        }
    }
    plan_y_sin = fftw_plan_dft_r2c_1d(ny, ex_vector_y_sin[0], fft_result_y_sin[0], FFTW_MEASURE);
    plan_y_cos = fftw_plan_dft_r2c_1d(ny, ex_vector_y_cos[0], fft_result_y_cos[0], FFTW_MEASURE);

    ex_vector_y_sin_even  = new double*[nx];
    ex_vector_y_cos_even  = new double*[nx];
    ex_vector_y_sin_odd   = new double*[nx];
    ex_vector_y_cos_odd   = new double*[nx];
    fc_y                  = new double*[nx];
    fs_y                  = new double*[nx];
    fft_result_y_sin_even = new fftw_complex*[nx];
    fft_result_y_cos_even = new fftw_complex*[nx];
    fft_result_y_sin_odd  = new fftw_complex*[nx];
    fft_result_y_cos_odd  = new fftw_complex*[nx];
    for (int i = 0; i < nx; i++)
    {
        ex_vector_y_sin_even[i]  = new double[ny];
        ex_vector_y_cos_even[i]  = new double[ny];
        ex_vector_y_sin_odd[i]   = new double[ny];
        ex_vector_y_cos_odd[i]   = new double[ny];
        fc_y[i]                  = new double[ny];
        fs_y[i]                  = new double[ny];
        fft_result_y_sin_even[i] = new fftw_complex[ny / 2 + 1];
        fft_result_y_cos_even[i] = new fftw_complex[ny / 2 + 1];
        fft_result_y_sin_odd[i]  = new fftw_complex[ny / 2 + 1];
        fft_result_y_cos_odd[i]  = new fftw_complex[ny / 2 + 1];
        for (int j = 0; j < ny; j++)
        {
            ex_vector_y_sin_even[i][j] = 0.0;
            ex_vector_y_cos_even[i][j] = 0.0;
            ex_vector_y_sin_odd[i][j]  = 0.0;
            ex_vector_y_cos_odd[i][j]  = 0.0;
            fc_y[i][j]                 = 0.0;
            fs_y[i][j]                 = 0.0;
        }
    }
    plan_y_sin_even = fftw_plan_dft_r2c_1d(ny, ex_vector_y_sin_even[0], fft_result_y_sin_even[0], FFTW_MEASURE);
    plan_y_cos_even = fftw_plan_dft_r2c_1d(ny, ex_vector_y_cos_even[0], fft_result_y_cos_even[0], FFTW_MEASURE);
    plan_y_sin_odd  = fftw_plan_dft_r2c_1d(ny, ex_vector_y_sin_odd[0], fft_result_y_sin_odd[0], FFTW_MEASURE);
    plan_y_cos_odd  = fftw_plan_dft_r2c_1d(ny, ex_vector_y_cos_odd[0], fft_result_y_cos_odd[0], FFTW_MEASURE);

    sqr_2_ny   = std::sqrt(2.0 / ny);
    cos_ipi_ny = new double[ny];
    sin_ipi_ny = new double[ny];
    for (int j = 0; j < ny; j++)
    {
        cos_ipi_ny[j] = std::cos(pi * (2.0 * j + 1.0) / 4.0);
        sin_ipi_ny[j] = std::sin(pi * (2.0 * j + 1.0) / 4.0);
    }
}

void PoissonFFT2D_PP::transform(const field2& f, field2& f_hat)
{
    OPENMP_PARALLEL_FOR(if (nx * ny >= 32768))
    for (int i = 0; i < nx; i++)
    {
        for (int j = 0; j < ny - 1; j++) ex_vector_y_sin[i][j + 1] = f(i, j);
        fftw_execute_dft_r2c(plan_y_sin, ex_vector_y_sin[i], fft_result_y_sin[i]);
        for (int j = 0; j < ny / 2; j++)
        {
            if (j < ny / 2 - 1)
            {
                ts_y[i][2 * j + 2] = -1. * fft_result_y_sin[i][ny / 2 - j - 1][1];
            }
            ts_y[i][2 * j + 1] = -1. * fft_result_y_sin[i][ny / 2 - j - 1][1];
        }
        int curr_sign = 1;
        for (int j = 0; j < ny - 1; j++)
        {
            ex_vector_y_cos[i][j + 1] = curr_sign * f(i, j);
            curr_sign                 = -1 * curr_sign;
        }
        fftw_execute_dft_r2c(plan_y_cos, ex_vector_y_cos[i], fft_result_y_cos[i]);
        for (int j = 0; j < ny / 2; j++)
        {
            tc_y[i][2 * j]     = f(i, ny - 1) - fft_result_y_cos[i][j][0];
            tc_y[i][2 * j + 1] = f(i, ny - 1) - fft_result_y_cos[i][j + 1][0];
        }
        for (int j = 0; j < ny; j++)
        {
            f_hat(i, j) = sqr_2_ny * (cos_ipi_ny[j] * ts_y[i][j] + sin_ipi_ny[j] * tc_y[i][j]);
        }
    }
}

void PoissonFFT2D_PP::transform_transpose(const field2& p_hat, field2& p)
{
    OPENMP_PARALLEL_FOR(if (nx * ny >= 32768))
    for (int i = 0; i < nx; i++)
    {
        for (int j = 0; j < ny / 2; j++)
        {
            ex_vector_y_cos_even[i][j]             = cos_ipi_ny[2 * j] * p_hat(i, 2 * j);
            ex_vector_y_cos_odd[i][j + 1]          = cos_ipi_ny[2 * j + 1] * p_hat(i, 2 * j + 1);
            ex_vector_y_sin_even[i][ny / 2 - j]    = sin_ipi_ny[2 * j] * p_hat(i, 2 * j);
            ex_vector_y_sin_odd[i][ny / 2 - j - 1] = sin_ipi_ny[2 * j + 1] * p_hat(i, 2 * j + 1);
        }
        fftw_execute_dft_r2c(plan_y_cos_even, ex_vector_y_cos_even[i], fft_result_y_cos_even[i]);
        fftw_execute_dft_r2c(plan_y_cos_odd, ex_vector_y_cos_odd[i], fft_result_y_cos_odd[i]);
        fftw_execute_dft_r2c(plan_y_sin_even, ex_vector_y_sin_even[i], fft_result_y_sin_even[i]);
        fftw_execute_dft_r2c(plan_y_sin_odd, ex_vector_y_sin_odd[i], fft_result_y_sin_odd[i]);
        int curr_sign = -1;
        for (int j = 0; j < ny / 2; j++)
        {
            fc_y[i][j] = curr_sign * (fft_result_y_cos_even[i][j + 1][1] + fft_result_y_cos_odd[i][j + 1][1]);
            fs_y[i][j] = fft_result_y_sin_even[i][j + 1][0] + fft_result_y_sin_odd[i][j + 1][0];
            curr_sign  = -1 * curr_sign;
        }
        for (int j = 0; j < ny / 2 - 1; j++)
        {
            fc_y[i][(ny / 2) + j] = -1. * fc_y[i][ny / 2 - 2 - j];
            fs_y[i][(ny / 2) + j] = fs_y[i][ny / 2 - 2 - j];
        }
        fs_y[i][ny - 1] = fft_result_y_sin_even[i][0][0] + fft_result_y_sin_odd[i][0][0];
        for (int j = 0; j < ny; j++) p(i, j) = sqr_2_ny * (fc_y[i][j] + fs_y[i][j]);
    }
}