// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/algo/Hex27Mesher.hpp"
#include "paacs/topo/ElementTraits.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>

namespace paacs::algo {
namespace {
using mesh::CellType;
using mesh::Classification;
constexpr double infinity = std::numeric_limits<double>::infinity();
static_assert(std::numeric_limits<double>::is_iec559);

struct Interval {
    double lower = 0;
    double upper = 0;
};

Interval exact(double x) { return {x, x}; }
Interval bounded(double lower, double upper) {
    return {std::nextafter(lower, -infinity), std::nextafter(upper, infinity)};
}
Interval operator+(Interval a, Interval b) {
    return bounded(a.lower + b.lower, a.upper + b.upper);
}
Interval operator-(Interval a, Interval b) {
    return bounded(a.lower - b.upper, a.upper - b.lower);
}
Interval operator*(Interval a, Interval b) {
    const std::array<double, 4> products{
        a.lower * b.lower, a.lower * b.upper, a.upper * b.lower, a.upper * b.upper};
    return bounded(*std::min_element(products.begin(), products.end()),
                   *std::max_element(products.begin(), products.end()));
}
bool finite(Interval interval) {
    return std::isfinite(interval.lower) && std::isfinite(interval.upper)
        && interval.lower <= interval.upper;
}
bool finite(Vec3 point) {
    return std::isfinite(point.x) && std::isfinite(point.y) && std::isfinite(point.z);
}

using Bounds = std::array<Interval, 3>;
using BernsteinCube = std::array<Bounds, 27>;
constexpr std::array<std::size_t, 3> strides{1, 3, 9};

std::size_t tensorIndex(topo::RefCoord p) {
    return static_cast<std::size_t>(p.x + 1) +
           3 * static_cast<std::size_t>(p.y + 1) +
           9 * static_cast<std::size_t>(p.z + 1);
}

bool prepare(const std::array<Vec3, 27> &points, BernsteinCube &cube) {
    double scale = 0;
    for (Vec3 point : points) {
        if (!finite(point)) return false;
        const Vec3 delta = point - points.front();
        scale = std::max({scale, std::abs(delta.x), std::abs(delta.y), std::abs(delta.z)});
    }
    if (!(scale > 0) || !std::isfinite(scale)) return false;
    const auto factor = exact(std::scalbn(1.0, std::clamp(-std::ilogb(scale), -1023, 1023)));
    for (std::size_t i = 0; i < points.size(); ++i) {
        const auto &p = points[i];
        const auto &origin = points.front();
        cube[tensorIndex(topo::detail::kHex27Ref[i])] = {
            (exact(p.x) - exact(origin.x)) * factor,
            (exact(p.y) - exact(origin.y)) * factor,
            (exact(p.z) - exact(origin.z)) * factor};
    }
    for (std::size_t stride : strides) {
        for (std::size_t first = 0; first < cube.size(); ++first) {
            if ((first / stride) % 3 != 0) continue;
            for (std::size_t d = 0; d < 3; ++d)
                cube[first + stride][d] = cube[first + stride][d] * exact(2)
                    - (cube[first][d] + cube[first + 2 * stride][d]) * exact(0.5);
        }
    }
    return std::all_of(cube.begin(), cube.end(), [](const Bounds &p) {
        return std::all_of(p.begin(), p.end(), [](Interval x) { return finite(x); });
    });
}

Interval determinantBound(const BernsteinCube &cube) {
    std::array<Bounds, 3> derivative;
    for (std::size_t p = 0; p < derivative.size(); ++p) {
        const auto stride = strides[p];
        auto &axis = derivative[p];
        axis.fill({infinity, -infinity});
        for (std::size_t i = 0; i < cube.size(); ++i) {
            if ((i / stride) % 3 == 2) continue;
            for (std::size_t d = 0; d < axis.size(); ++d) {
                const auto difference = cube[i + stride][d] - cube[i][d];
                axis[d].lower = std::min(axis[d].lower, difference.lower);
                axis[d].upper = std::max(axis[d].upper, difference.upper);
            }
        }
    }
    // Each derivative omits a positive common factor of two. We only
    // certify the determinant sign, including after reference subdivision.
    const auto &[u, v, w] = derivative;
    return u[0] * (v[1] * w[2] - v[2] * w[1])
         - u[1] * (v[0] * w[2] - v[2] * w[0])
         + u[2] * (v[0] * w[1] - v[1] * w[0]);
}

void split(const BernsteinCube &cube, std::size_t stride,
           BernsteinCube &left, BernsteinCube &right) {
    for (std::size_t first = 0; first < cube.size(); ++first) {
        if ((first / stride) % 3 != 0) continue;
        const auto middle = first + stride;
        const auto last = middle + stride;
        for (std::size_t d = 0; d < 3; ++d) {
            const auto a = (cube[first][d] + cube[middle][d]) * exact(0.5);
            const auto b = (cube[middle][d] + cube[last][d]) * exact(0.5);
            const auto center = (a + b) * exact(0.5);
            left[first][d] = cube[first][d];
            left[middle][d] = a;
            left[last][d] = right[first][d] = center;
            right[middle][d] = b;
            right[last][d] = cube[last][d];
        }
    }
}

struct Stop { Hex27Reason reason; };
void require(bool condition, Hex27Reason reason) {
    if (!condition) throw Stop{reason};
}
void poll(const std::atomic<bool> *cancel) {
    require(!cancel || !cancel->load(std::memory_order_relaxed), Hex27Reason::Cancelled);
}

bool certify(const BernsteinCube &cube, unsigned depth, std::uint64_t &boxes,
             std::uint64_t limit, const std::atomic<bool> *cancel) {
    poll(cancel);
    require(boxes < limit, Hex27Reason::BudgetExceeded);
    ++boxes;
    const Interval determinant = determinantBound(cube);
    if (finite(determinant) && determinant.lower > 0) return true;
    constexpr unsigned maximumDepth = 12;
    if (!finite(determinant) || determinant.upper <= 0 || depth == maximumDepth)
        return false;
    BernsteinCube left{}, right{};
    split(cube, strides[depth % 3], left, right);
    return certify(left, depth + 1, boxes, limit, cancel)
        && certify(right, depth + 1, boxes, limit, cancel);
}

Vec3 midpoint(Vec3 a, Vec3 b) {
    return {std::midpoint(a.x, b.x), std::midpoint(a.y, b.y), std::midpoint(a.z, b.z)};
}

template<std::size_t N>
Vec3 center(const mesh::Mesh &mesh, const std::array<Index, N> &ids) {
    if constexpr (N == 2) {
        return midpoint(mesh.node(ids[0]), mesh.node(ids[1]));
    } else {
        std::array<Index, N / 2> first{}, last{};
        std::copy_n(ids.begin(), first.size(), first.begin());
        std::copy_n(ids.begin() + first.size(), last.size(), last.begin());
        return midpoint(center(mesh, first), center(mesh, last));
    }
}

double length(Vec3 p) { return std::hypot(p.x, p.y, p.z); }

struct AnnularMap {
    Hex27AnnularMap data;
    double coordinateError, minimumDirectionDot;

    explicit AnnularMap(Hex27AnnularMap map, double &errorEstimate) : data(map) {
        const double norm = length(data.axis);
        const double scale = std::max({std::abs(data.origin.x), std::abs(data.origin.y),
            std::abs(data.origin.z), data.outerRadius, data.height});
        require(finite(data.origin) && finite(data.axis) && norm > 0 && std::isfinite(norm) &&
                data.innerRadius > 0 && data.outerRadius > data.innerRadius && data.height > 0 &&
                std::isfinite(scale) && std::isfinite(data.maximumCadError) &&
                data.maximumCadError > 0 && data.angularSegments >= 8, Hex27Reason::InvalidSource);
        data.axis = data.axis / norm;
        coordinateError = 1024 * std::numeric_limits<double>::epsilon() * scale;
        require(std::min({data.innerRadius, data.outerRadius - data.innerRadius, data.height}) >
                    16 * coordinateError, Hex27Reason::InvalidSource);
        const double angle = 2 * std::numbers::pi / data.angularSegments;
        minimumDirectionDot = std::cos(angle + 16 * coordinateError / data.innerRadius);
        // Vector-valued quadratic interpolation remainder: the norm of the
        // third angular derivative is at most R and the nodal product on
        // [0,1] is at most 1. Add a coordinate-scale allowance for placement.
        errorEstimate = data.outerRadius * angle * angle * angle / 6 + coordinateError;
        require(std::isfinite(errorEstimate) && errorEstimate <= data.maximumCadError,
                Hex27Reason::InvalidSource);
    }

    template<std::size_t N>
    Vec3 interpolate(const mesh::Mesh &source, const std::array<Index, N> &nodes) const {
        std::array<Vec3, N> directions{};
        double r = 0, z = 0;
        Vec3 direction{};
        for (std::size_t i = 0; i < N; ++i) {
            const Vec3 relative = source.node(nodes[i]) - data.origin;
            const double axial = relative.dot(data.axis);
            const Vec3 radial = relative - data.axis * axial;
            const double radius = length(radial);
            require(std::isfinite(radius) && std::isfinite(axial) &&
                    axial >= -coordinateError && axial <= data.height + coordinateError &&
                    radius >= data.innerRadius - coordinateError &&
                    radius <= data.outerRadius + coordinateError, Hex27Reason::InvalidSource);
            directions[i] = radial / radius;
            for (std::size_t j = 0; j < i; ++j)
                require(directions[i].dot(directions[j]) >= minimumDirectionDot,
                        Hex27Reason::InvalidSource);
            r += radius / static_cast<double>(N);
            z += axial / static_cast<double>(N);
            direction = direction + directions[i];
        }
        if (std::abs(r - data.innerRadius) <= coordinateError) r = data.innerRadius;
        if (std::abs(r - data.outerRadius) <= coordinateError) r = data.outerRadius;
        if (std::abs(z) <= coordinateError) z = 0;
        if (std::abs(z - data.height) <= coordinateError) z = data.height;
        const double norm = length(direction);
        require(std::isfinite(norm) && norm > 0, Hex27Reason::InvalidSource);
        const auto point = data.origin + data.axis * z + direction * (r / norm);
        require(finite(point), Hex27Reason::InvalidSource);
        return point;
    }
};

// The Q2 determinant is degree <= 5 along each reference axis, so tensor
// three-point Gauss quadrature integrates its polynomial exactly before
// floating-point rounding. Work per certified cell is fixed.
double integratedHexVolume(const std::array<Vec3, 27>& points) {
    std::array<std::array<double, 3>, 3> basis{}, derivative{};
    const double delta = std::sqrt(0.6) * .5;
    const std::array samples{.5 - delta, .5, .5 + delta};
    constexpr std::array weights{5.0 / 18, 4.0 / 9, 5.0 / 18};
    std::array<Vec3, 27> tensor{};
    for (std::size_t i = 0; i < points.size(); ++i)
        tensor[tensorIndex(topo::detail::kHex27Ref[i])] = points[i] - points.front();
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const double t = samples[i];
        basis[i] = {(2 * t - 1) * (t - 1), 4 * t * (1 - t), t * (2 * t - 1)};
        derivative[i] = {4 * t - 3, 4 - 8 * t, 4 * t - 1};
    }
    double volume = 0;
    for (std::size_t k = 0; k < 3; ++k)
        for (std::size_t j = 0; j < 3; ++j)
            for (std::size_t i = 0; i < 3; ++i) {
                Vec3 u{}, v{}, w{};
                for (std::size_t z = 0; z < 3; ++z)
                    for (std::size_t y = 0; y < 3; ++y)
                        for (std::size_t x = 0; x < 3; ++x) {
                            const auto p = tensor[x + 3 * y + 9 * z];
                            u = u + p * (derivative[i][x] * basis[j][y] * basis[k][z]);
                            v = v + p * (basis[i][x] * derivative[j][y] * basis[k][z]);
                            w = w + p * (basis[i][x] * basis[j][y] * derivative[k][z]);
                        }
                volume += u.dot(v.cross(w)) * weights[i] * weights[j] * weights[k];
            }
    return volume;
}

struct Elevation {
    const mesh::Mesh &source;
    const Hex27Limits &limits;
    Hex27Outcome &result;
    mesh::Mesh local;
    std::map<std::array<Index, 2>, Index> edges;
    std::map<std::array<Index, 4>, Index> faces;
    std::optional<AnnularMap> annulus;
    std::uint64_t workingBytes = 0;
    double volumeResidual = 0;

    void addOutput(std::uint64_t bytes) {
        require(bytes <= limits.maximumOutputBytes - result.outputBytes, Hex27Reason::BudgetExceeded);
        result.outputBytes += bytes;
    }
    template<std::size_t N>
    Vec3 place(const std::array<Index, N>& key) const {
        return annulus ? annulus->interpolate(source, key) : center(source, key);
    }
    Index addNode(Vec3 point, Classification owner) {
        require(static_cast<std::uint64_t>(local.nodeCount()) < limits.maximumNodes,
                Hex27Reason::BudgetExceeded);
        addOutput(sizeof(Vec3) + sizeof(Classification));
        return local.addNode(point, owner);
    }
    template<std::size_t N>
    Index shared(std::array<Index, N> key, Classification owner,
                 std::map<std::array<Index, N>, Index> &index) {
        std::sort(key.begin(), key.end());
        const auto existing = index.lower_bound(key);
        if (existing != index.end() && existing->first == key) return existing->second;
        constexpr auto entryBytes = sizeof(std::pair<const std::array<Index, N>, Index>)
                                  + 4 * sizeof(void *);
        require(entryBytes <= limits.maximumWorkingBytes - workingBytes, Hex27Reason::BudgetExceeded);
        workingBytes += entryBytes;
        const auto node = addNode(place(key), owner);
        index.emplace_hint(existing, key, node);
        return node;
    }
    Index edge(Index first, Index second, Classification owner) {
        const auto a = source.nodeClass(first);
        const auto b = source.nodeClass(second);
        if (a == b && a.dim > 0 && a.dim < owner.dim) owner = a;
        return shared(std::array<Index, 2>{first, second}, owner, edges);
    }
    void copyCornersAndPromoteBoundary() {
        for (Index i = 0; i < source.nodeCount(); ++i) {
            if (i % 1024 == 0) poll(limits.audit.cancellation);
            const auto owner = source.nodeClass(i);
            require(owner.dim >= 0 && owner.dim <= 3 && owner.tag >= 0, Hex27Reason::InvalidSource);
            addNode(source.node(i), owner);
        }
        // Explicit curve ownership takes precedence over a face or volume.
        for (Index i = 0; i < source.cellCount(); ++i) {
            if (i % 1024 == 0) poll(limits.audit.cancellation);
            const auto &cell = source.cell(i);
            if (cell.type != CellType::Line2) continue;
            const auto *p = source.cellNodes(i);
            edge(p[0], p[1], cell.onEntity);
        }
        for (Index i = 0; i < source.cellCount(); ++i) {
            if (i % 1024 == 0) poll(limits.audit.cancellation);
            const auto &cell = source.cell(i);
            if (cell.type != CellType::Quad4) continue;
            const auto *p = source.cellNodes(i);
            for (std::size_t k = 0; k < 4; ++k)
                edge(p[k], p[(k + 1) % 4], cell.onEntity);
            shared(std::array<Index, 4>{p[0], p[1], p[2], p[3]}, cell.onEntity, faces);
        }
    }
    void promote(Index i) {
        const auto &cell = source.cell(i);
        const auto *p = source.cellNodes(i);
        const auto owner = cell.onEntity;
        auto add = [&](CellType type, std::span<const Index> nodes) {
            addOutput(sizeof(mesh::Cell) + nodes.size_bytes());
            local.addCell(type, nodes, owner);
        };
        if (cell.type == CellType::Line2) {
            const std::array<Index, 3> nodes{p[0], p[1], edge(p[0], p[1], owner)};
            add(CellType::Line3, nodes);
            return;
        }
        if (cell.type == CellType::Quad4) {
            std::array<Index, 9> nodes{};
            std::copy_n(p, 4, nodes.begin());
            for (std::size_t k = 0; k < 4; ++k)
                nodes[4 + k] = edge(p[k], p[(k + 1) % 4], owner);
            nodes[8] = shared(std::array<Index, 4>{p[0], p[1], p[2], p[3]}, owner, faces);
            add(CellType::Quad9, nodes);
            ++result.boundaryQuad9;
            return;
        }
        std::array<Index, 27> nodes{};
        std::copy_n(p, 8, nodes.begin());
        const auto &hex = topo::traits(topo::ElementType::Hex8);
        for (std::size_t k = 0; k < hex.edgeCount; ++k) {
            const auto e = hex.edges[k];
            nodes[8 + k] = edge(p[e.a], p[e.b], owner);
        }
        for (std::size_t k = 0; k < hex.faceCount; ++k) {
            const auto &f = hex.faces[topo::detail::kHex27CenterFaces[k]];
            nodes[20 + k] = shared(
                std::array<Index, 4>{p[f.v[0]], p[f.v[1]], p[f.v[2]], p[f.v[3]]},
                owner, faces);
        }
        std::array<Index, 8> corners{};
        std::copy_n(p, corners.size(), corners.begin());
        nodes[26] = addNode(place(corners), owner);
        std::array<Vec3, 27> points{};
        for (std::size_t k = 0; k < points.size(); ++k) points[k] = local.node(nodes[k]);
        BernsteinCube cube{};
        require(prepare(points, cube) &&
                certify(cube, 0, result.certificateBoxes, limits.maximumCertificateBoxes,
                        limits.audit.cancellation), Hex27Reason::UncertifiedJacobian);
        if (annulus) {
            const double volume = integratedHexVolume(points);
            require(std::isfinite(volume) && volume > 0, Hex27Reason::UncertifiedJacobian);
            const auto corrected = volume - volumeResidual;
            const auto next = result.volume + corrected;
            volumeResidual = (next - result.volume) - corrected;
            result.volume = next;
        }
        add(CellType::Hex27, nodes);
        ++result.certifiedCells;
    }
};
} // namespace

bool positiveHex27Jacobian(const std::array<Vec3, 27> &points) noexcept {
    try {
        BernsteinCube cube{};
        std::uint64_t boxes = 0;
        return prepare(points, cube) && certify(cube, 0, boxes, 8191, nullptr);
    } catch (...) {
        return false;
    }
}

Hex27Outcome elevateHex27(const mesh::Mesh &source, const Hex27Limits &limits,
                          mesh::Mesh &destination) noexcept {
    Hex27Outcome result;
    try {
        poll(limits.audit.cancellation);
        require(static_cast<std::uint64_t>(source.nodeCount()) <= limits.maximumNodes &&
                static_cast<std::uint64_t>(source.cellCount()) <= limits.maximumCells,
                Hex27Reason::BudgetExceeded);
        for (Index i = 0; i < source.cellCount(); ++i) {
            if (i % 1024 == 0) poll(limits.audit.cancellation);
            const auto &cell = source.cell(i);
            require((cell.type == CellType::Hex8 && cell.onEntity.dim == 3) ||
                    (cell.type == CellType::Quad4 && cell.onEntity.dim == 2) ||
                    (cell.type == CellType::Line2 && cell.onEntity.dim == 1),
                    Hex27Reason::InvalidSource);
            require(cell.onEntity.tag >= 0, Hex27Reason::InvalidSource);
        }
        const auto audit = mesh::auditLinearVolumeBoundary(source, limits.audit);
        require(!audit.cancelled, Hex27Reason::Cancelled);
        require(!audit.allocationFailed, Hex27Reason::AllocationFailed);
        require(!audit.budgetExceeded, Hex27Reason::BudgetExceeded);
        require(audit.complete && audit.valid && audit.volumeCells > 0 && audit.exteriorFaces > 0,
                Hex27Reason::InvalidSource);
        Elevation elevation{source, limits, result, {}, {}, {}, {}};
        if (limits.annulus)
            elevation.annulus.emplace(*limits.annulus, result.maximumCadErrorEstimate);
        elevation.copyCornersAndPromoteBoundary();
        for (Index i = 0; i < source.cellCount(); ++i) {
            if (i % 1024 == 0) poll(limits.audit.cancellation);
            elevation.promote(i);
        }
        poll(limits.audit.cancellation);
        destination.swap(elevation.local);
        result.published = true;
        result.reason = Hex27Reason::None;
    } catch (const Stop &stop) {
        result.reason = stop.reason;
    } catch (const std::bad_alloc &) {
        result.reason = Hex27Reason::AllocationFailed;
    } catch (const std::length_error &) {
        result.reason = Hex27Reason::BudgetExceeded;
    } catch (...) {
        result.reason = Hex27Reason::InternalError;
    }
    return result;
}

const char *hex27ReasonName(Hex27Reason reason) noexcept {
    switch (reason) {
    case Hex27Reason::None: return "none";
    case Hex27Reason::InvalidSource: return "invalid_source";
    case Hex27Reason::UncertifiedJacobian: return "uncertified_jacobian";
    case Hex27Reason::BudgetExceeded: return "budget_exceeded";
    case Hex27Reason::Cancelled: return "cancelled";
    case Hex27Reason::AllocationFailed: return "allocation_failed";
    case Hex27Reason::InternalError: return "internal_error";
    }
    return "internal_error";
}

} // namespace paacs::algo
