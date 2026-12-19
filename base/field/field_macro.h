#pragma once
#include <cassert>
#include <cstdio>
#include <string>

#ifndef NDEBUG

inline void assert_msg(bool cond, const std::string& msg)
{
    if (!cond)
    {
        std::fprintf(stderr, "Assertion failed: %s\n", msg.c_str());
        assert(cond);
    }
}

inline void field_assert_fail(const std::string& name, const char* detail)
{
    std::fprintf(stderr, "Assertion failed: %s%s\n", name.c_str(), detail);
}

#    define FIELD_ASSERT_CHECK(cond, name, detail)       \
        do                                               \
        {                                                \
            if (!(cond))                                 \
            {                                            \
                field_assert_fail((name), (detail));     \
                assert(false && #cond);                  \
            }                                            \
        } while (0)

#    define ASSERT_BOUNDS(i, nx, name) FIELD_ASSERT_CHECK((i) >= 0 && (i) < (nx), name, ": i out of bounds")

// ---- 2D field checks ----
#    define ASSERT_FIELD2_POSITIVE(i, j, name)                 \
        do                                                     \
        {                                                      \
            FIELD_ASSERT_CHECK((i) >= 0, name, ": i >= 0 failed"); \
            FIELD_ASSERT_CHECK((j) >= 0, name, ": j >= 0 failed"); \
        } while (0)

#    define ASSERT_FIELD2_BOUNDS(i, j, nx, ny, name)                             \
        do                                                                       \
        {                                                                        \
            FIELD_ASSERT_CHECK((i) >= 0 && (i) < (nx), name, ": i out of bounds"); \
            FIELD_ASSERT_CHECK((j) >= 0 && (j) < (ny), name, ": j out of bounds"); \
        } while (0)

// ---- 3D field checks ----
#    define ASSERT_FIELD3_POSITIVE(i, j, k, name)              \
        do                                                     \
        {                                                      \
            FIELD_ASSERT_CHECK((i) >= 0, name, ": i >= 0 failed"); \
            FIELD_ASSERT_CHECK((j) >= 0, name, ": j >= 0 failed"); \
            FIELD_ASSERT_CHECK((k) >= 0, name, ": k >= 0 failed"); \
        } while (0)

#    define ASSERT_FIELD3_BOUNDS(i, j, k, nx, ny, nz, name)                      \
        do                                                                       \
        {                                                                        \
            FIELD_ASSERT_CHECK((i) >= 0 && (i) < (nx), name, ": i out of bounds"); \
            FIELD_ASSERT_CHECK((j) >= 0 && (j) < (ny), name, ": j out of bounds"); \
            FIELD_ASSERT_CHECK((k) >= 0 && (k) < (nz), name, ": k out of bounds"); \
        } while (0)

#else // NDEBUG defined → disable all asserts

#    define ASSERT_BOUNDS(i, nx, name)                      ((void)0)
#    define ASSERT_FIELD2_POSITIVE(i, j, name)              ((void)0)
#    define ASSERT_FIELD2_BOUNDS(i, j, nx, ny, name)        ((void)0)
#    define ASSERT_FIELD3_POSITIVE(i, j, k, name)           ((void)0)
#    define ASSERT_FIELD3_BOUNDS(i, j, k, nx, ny, nz, name) ((void)0)

#endif
