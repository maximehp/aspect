#pragma once

// Linear blend skinning support. See ../../README.md for precision limits.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>

namespace aspect::skin {

struct Influence {
    std::uint16_t bone[8];
    float weight[8];
};
struct Vertex {
    float position[3], normal[3], uv[2];
};
static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559);
static_assert(sizeof(Influence) == 48 && offsetof(Influence, weight) == 16);
static_assert(sizeof(Vertex) == 32 && offsetof(Vertex, normal) == 12 && offsetof(Vertex, uv) == 24);

using Point = std::array<float, 3>;
using Matrix = std::array<float, 16>; // column-major affine, bottom row 0 0 0 1
struct Box {
    static constexpr float inf = std::numeric_limits<float>::infinity();
    Point lo{inf, inf, inf}, hi{-inf, -inf, -inf};
    bool empty() const { return lo[0] > hi[0]; }

    void extend(Point p) {
        for (unsigned k = 0; k < 3; ++k) {
            lo[k] = std::min(lo[k], p[k]);
            hi[k] = std::max(hi[k], p[k]);
        }
    }
};

// One local support box per used bone, plus the unmoving zero-weight vertices.
// No borrowed storage. Rebuild after changing rest positions or influences.
class Support {
    std::map<std::uint16_t, Box> joints_;
    Box fixed_;

public:
    bool add(Point p, const Influence& w) {
        for (float x : p) if (!std::isfinite(x)) return false;
        float sum = 0;
        for (float a : w.weight) {
            if (!(a >= 0)) return false;
            sum += a;
        }
        if (!std::isfinite(sum)) return false;
        if (sum == 0) fixed_.extend(p);
        for (unsigned k = 0; k < 8; ++k)
            if (w.weight[k] > 0) joints_[w.bone[k]].extend(p);
        return true;
    }

    // Read only referenced palette entries. Failure leaves result untouched.
    // Round the final conversion outward. Double accumulation and the GPU
    // blend can still differ. Validate an application margin before rejection.
    template<class ReadMatrix>
    bool bounds(std::size_t count, ReadMatrix read, Box& result) const {
        Box out = fixed_;
        for (const auto& [joint, b] : joints_) {
            if (joint >= count) return false;
            const Matrix m = read(joint);
            if (m[3] != 0 || m[7] != 0 || m[11] != 0 || m[15] != 1) return false;
            Point lo{}, hi{};
            for (unsigned i = 0; i < 3; ++i) {
                double lower = m[12+i], upper = lower;
                for (unsigned j = 0; j < 3; ++j) {
                    const double a = m[4*j+i];
                    lower += a * (a < 0 ? b.hi[j] : b.lo[j]);
                    upper += a * (a < 0 ? b.lo[j] : b.hi[j]);
                }
                constexpr double limit = std::numeric_limits<float>::max();
                if (!(lower >= -limit && lower <= upper && upper <= limit)) return false;
                lo[i] = static_cast<float>(lower);
                hi[i] = static_cast<float>(upper);
                if (lo[i] > lower) lo[i] = std::nextafter(lo[i], -Box::inf);
                if (hi[i] < upper) hi[i] = std::nextafter(hi[i], Box::inf);
            }
            out.extend(lo);
            out.extend(hi);
        }
        if (out.empty()) return false;
        result = out;
        return true;
    }
};

} // namespace aspect::skin
