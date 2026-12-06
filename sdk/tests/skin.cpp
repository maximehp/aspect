#include <aspect/skin.h>
#include <cassert>
#include <random>

using namespace aspect::skin;
constexpr Matrix identity{1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1};

int main() {
    Support s;
    Box result;
    auto id = [](unsigned) { return identity; };
    assert(!s.bounds(0, id, result));
    Influence w{};
    w.bone[0] = 65535;
    assert(s.add({-5,0,0}, w)); // zero weights ignore all joint IDs
    assert(s.bounds(0, id, result) && result.lo[0] == -5);
    w.weight[7] = -1;
    assert(!s.add({}, w));
    w.weight[7] = std::nanf("");
    assert(!s.add({}, w));
    w.weight[7] = 1;
    assert(!s.add({Box::inf,0,0}, w));
    w.weight[0] = 3;
    assert(s.add({1,2,3}, w));
    assert(!s.bounds(65535, id, result));
    assert(result.hi[0] == -5);
    assert(!s.bounds(65536, [](unsigned) { return Matrix{}; }, result));
    unsigned reads = 0;
    assert(s.bounds(65536, [&](unsigned j) {
        ++reads;
        Matrix m = identity;
        m[0] = -2; m[4] = 3; m[12] = j ? 10 : -3;
        return m;
    }, result));
    assert(reads == 2 && result.lo[0] == -5 && result.hi[0] == 14);

    // A float center minus half extent incorrectly moved the lower endpoint
    // to .010009765625 even under identity. Preserve both input endpoints.
    Support wide;
    Influence rigid{};
    rigid.weight[0] = 1;
    assert(wide.add({.01f,0,0}, rigid) && wide.add({400,0,0}, rigid));
    assert(wide.bounds(1, id, result));
    assert(result.lo[0] == .01f && result.hi[0] == 400);
    assert(wide.bounds(1, [](unsigned) {
        Matrix m = identity;
        m[12] = .01f;
        return m;
    }, result));
    assert(result.hi[0] >= 400.0 + .01f);
    assert(!wide.bounds(1, [](unsigned) {
        Matrix m = identity;
        m[0] = std::numeric_limits<float>::max();
        return m;
    }, result));

    // Compare against independent per-vertex double evaluation under changing
    // affine transforms, unnormalized weights and repeated joint references.
    std::mt19937 rng(7);
    std::uniform_real_distribution<float> signedUnit(-1,1);
    std::array<Point, 73> points;
    std::array<Influence, 73> weights{};
    Support cloud;
    for (unsigned i = 0; i < points.size(); ++i) {
        for (auto& x : points[i]) x = signedUnit(rng);
        for (int k = 0; k < 8; ++k) {
            weights[i].bone[k] = rng()%11;
            weights[i].weight[k] = std::abs(signedUnit(rng));
        }
        assert(cloud.add(points[i], weights[i]));
    }
    for (int pose = 0; pose < 32; ++pose) {
        std::array<Matrix, 11> palette;
        for (auto& m : palette) {
            m = identity;
            for (int k = 0; k < 16; ++k) if (k%4 != 3) m[k] = signedUnit(rng);
        }
        assert(cloud.bounds(palette.size(), [&](unsigned j) { return palette.at(j); }, result));
        for (unsigned i = 0; i < points.size(); ++i) {
            for (int c = 0; c < 3; ++c) {
                double total = 0, sum = 0;
                for (int k = 0; k < 8; ++k) {
                    const auto& m = palette[weights[i].bone[k]];
                    double t = m[12+c];
                    for (int j = 0; j < 3; ++j) t += double(m[4*j+c])*points[i][j];
                    total += weights[i].weight[k]*t;
                    sum += weights[i].weight[k];
                }
                assert(total/sum >= result.lo[c] && total/sum <= result.hi[c]);
            }
        }
    }
}
