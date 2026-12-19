#pragma once

#include "base/location_boundary.h"
#include "field_macro.h"
#include <cstddef>
#include <string>

class field2
{
public:
    double* value = nullptr;

    field2() {}
    field2(int in_nx, int in_ny);
    field2(int in_nx, int in_ny, const std::string& in_name);
    field2(const std::string& in_name);
    ~field2();
    field2(const field2& rhs) noexcept;
    field2& operator=(const field2& rhs) noexcept;
    field2(field2&& rhs) noexcept { swap(*this, rhs); }
    field2& operator=(field2&& rhs) noexcept
    {
        if (this != &rhs)
        {
            swap(*this, rhs);
        }
        return *this;
    }

    void init(int in_nx, int in_ny, const std::string& in_name);
    void init(int in_nx, int in_ny);
    void deinit();

    // Basic calculation
    field2  operator+(const field2& rhs);
    field2  operator-(const field2& rhs);
    field2  operator*(const double a);
    field2  operator*(const field2& rhs);
    field2& operator*=(const double a);
    void    add_affine_transform(const double a, const field2& x, const double b);
    double  dot(const field2& A);
    double  norm();
    double  sum();
    double  squared_sum();
    double  mean_at_x_axis(int i);
    double  mean_at_y_axis(int j);

    // Boundary operation
    void xneg_bond_add(const double a, double* bound);
    void xpos_bond_add(const double a, double* bound);
    void yneg_bond_add(const double a, double* bound);
    void up_bond_add(const double a, double* bound);
    void bond_add(LocationType location, const double a, double* bound);

    void xneg_bond_add(const double a, const field2& neighbour);
    void xpos_bond_add(const double a, const field2& neighbour);
    void yneg_bond_add(const double a, const field2& neighbour);
    void up_bond_add(const double a, const field2& neighbour);
    void bond_add(LocationType location, const double a, const field2& neighbour);

    inline double& operator()(int i, int j)
    {
        ASSERT_FIELD2_BOUNDS(i, j, nx, ny, name);
        return value[static_cast<size_t>(i) * static_cast<size_t>(ny) + static_cast<size_t>(j)];
    }
    inline double operator()(int i, int j) const
    {
        ASSERT_FIELD2_BOUNDS(i, j, nx, ny, name);
        return value[static_cast<size_t>(i) * static_cast<size_t>(ny) + static_cast<size_t>(j)];
    }

    int     get_nx() const { return nx; }
    int     get_ny() const { return ny; }
    int     get_size_n() const { return size_n; }
    bool    set_size(int in_nx, int in_ny);
    inline double* get_ptr(int i, int j) const
    {
        ASSERT_FIELD2_BOUNDS(i, j, nx, ny, name);
        return value + static_cast<size_t>(ny) * static_cast<size_t>(i) + static_cast<size_t>(j);
    }
    inline double* get_ptr(int i) const
    {
        ASSERT_BOUNDS(i, size_n, name);
        return value + static_cast<size_t>(ny) * static_cast<size_t>(i);
    }
    const std::string get_name() const { return name; }
    void              set_name(const std::string& _name) { name = _name; }

    void clear(double clear_value = 0.0);

    friend void swap(field2& lhs, field2& rhs);
    void        transpose(field2& dst);

    void print() const;

protected:
    unsigned int nx = 0, ny = 0;
    unsigned int size_n = 0;
    std::string  name   = "Default";
};