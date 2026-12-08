#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/ShellDepthField.hpp"
#include "libslic3r/SurfaceZoneDistance.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"

using namespace Slic3r;
using Catch::Matchers::WithinAbs;

namespace {

// The nominal layer height of every test.
constexpr double H = 0.2;
// A level's edge is found to within a grid cell of 0.5 mm, plus the distance's own error.
constexpr double LEVEL_TOLERANCE = 0.55;

indexed_triangle_set box_between(const Vec3d &min, const Vec3d &max)
{
    const Vec3d          size = max - min;
    indexed_triangle_set its  = its_make_cube(size.x(), size.y(), size.z());
    for (stl_vertex &v : its.vertices)
        v += min.cast<float>();
    return its;
}

// The part of every test: a slab over x = 0..40, y = 0..20, z = 0..4.
indexed_triangle_set slab() { return box_between({ 0., 0., 0. }, { 40., 20., 4. }); }
// A z just below the slab's top face and one just above its bottom face, where the top and bottom layers are sampled.
constexpr double TOP_Z    = 4. - 0.5 * H;
constexpr double BOTTOM_Z = 0.5 * H;

// A box modifier over x = x0..x1 sticking out of the slab in Y, and in Z over z0..z1.
indexed_triangle_set modifier(double x0, double x1, double z0, double z1) { return box_between({ x0, -5., z0 }, { x1, 25., z1 }); }

// From n0 layers to n1, both without a minimum thickness, at the nominal layer height h.
ShellTaperProfile profile(int base_layers, int layers, double taper_ratio, double h = H) { return { base_layers, 0., layers, 0., taper_ratio, h }; }

ShellTaperZone zone(indexed_triangle_set mesh, const ShellTaperProfile &top, const ShellTaperProfile &bottom = {})
{
    ShellTaperZone out;
    out.mesh   = std::move(mesh);
    out.top    = top;
    out.bottom = bottom;
    return out;
}

// Every parameter the assertions depend on, set.
SurfaceZoneDistanceParams test_params()
{
    SurfaceZoneDistanceParams params;
    params.fine_edge         = 0.25;
    params.coarse_edge       = 0.5;
    params.edge_growth       = 0.1;
    params.surface_tolerance = 0.5;
    return params;
}

std::shared_ptr<const ShellDepthField> build_on_slab(const std::vector<ShellTaperZone> &zones) { return ShellDepthField::build({ slab() }, zones, test_params(), 1.); }

// The Z distances of the k-th layer from a surface, k = 0..count-1, with every layer h thick.
std::vector<double> uniform_offsets(size_t count, double h = H)
{
    std::vector<double> out;
    for (size_t k = 0; k < count; ++ k)
        out.emplace_back(double(k) * h);
    return out;
}

std::optional<size_t> top_layers(const ShellDepthField &field, double x) { return field.solid_layers(ShellSide::Top, Vec3d(x, 10., TOP_Z), uniform_offsets(12)); }

// The x extent along the line y = 10 of the part of polygons over x = x0..x1, empty if none.
std::optional<std::pair<double, double>> x_extent_at_middle(const Polygons &polygons, double x0 = -100., double x1 = 100.)
{
    Polygon line;
    line.points = { Point::new_scale(x0, 9.9), Point::new_scale(x1, 9.9), Point::new_scale(x1, 10.1), Point::new_scale(x0, 10.1) };
    const Polygons crossing = intersection(polygons, Polygons{ line });
    if (crossing.empty())
        return std::nullopt;
    const BoundingBox box = get_extents(crossing);
    return std::make_pair(unscaled(box.min.x()), unscaled(box.max.x()));
}

double area_mm2(const Polygons &polygons) { return area(polygons) * SCALING_FACTOR * SCALING_FACTOR; }

} // namespace

TEST_CASE("The rule of a shell taper profile runs linearly from the zone's to the base's over the taper", "[ShellDepthField]")
{
    // 3 layers with a 0.4 mm minimum, 0.6 mm deep, to 2 layers with a 1.2 mm minimum: L_s = 0.6 mm * 5 = 3 mm.
    const ShellTaperProfile thicker { 3, 0.4, 2, 1.2, 5., H };
    REQUIRE(thicker.active());
    CHECK(thicker.thickens());
    CHECK_THAT(thicker.taper_length(), WithinAbs(3., 1e-9));
    for (const auto &[distance, layers, thickness] : { std::tuple{ -1., 2., 1.2 }, std::tuple{ 0., 2., 1.2 }, std::tuple{ 1.5, 2.5, 0.8 },
                                                       std::tuple{ 3., 3., 0.4 }, std::tuple{ 9., 3., 0.4 } }) {
        CAPTURE(distance);
        const ShellRule rule = thicker.at(distance);
        CHECK_THAT(rule.layers, WithinAbs(layers, 1e-9));
        CHECK_THAT(rule.thickness, WithinAbs(thickness, 1e-9));
    }

    // To no shell layers: the minimum thickness counts only with layers, so it runs to 0 with them.
    const ShellTaperProfile none { 3, 0.4, 0, 1.2, 5., H };
    REQUIRE(none.active());
    CHECK_FALSE(none.thickens());
    CHECK_THAT(none.at(0.).thickness, WithinAbs(0., 1e-9));
    CHECK_THAT(none.at(1.5).layers, WithinAbs(1.5, 1e-9));
    CHECK_THAT(none.at(1.5).thickness, WithinAbs(0.2, 1e-9));

    // The same depth through other settings changes nothing: the base's rule everywhere.
    const ShellTaperProfile same { 3, 0.4, 2, 0.6, 5., H };
    CHECK_FALSE(same.active());
    CHECK_THAT(same.at(-1.).layers, WithinAbs(3., 1e-9));
    CHECK_THAT(same.at(-1.).thickness, WithinAbs(0.4, 1e-9));
}

TEST_CASE("A layer is in the shell under the stock rule", "[ShellDepthField]")
{
    const ShellRule rule { 2.5, 0.7 };
    CHECK(rule.solid(2, 2.));
    CHECK(rule.solid(3, 0.6));
    CHECK_FALSE(rule.solid(3, 0.7));
    CHECK_FALSE(ShellRule{ 2., 0. }.solid(2, 0.));
}

// Top shell 3 layers, 7 in the zone, taper ratio 5: the taper is 0.8 mm * 5 = 4 mm long, across the top face from where
// the modifier's sides cut it at x = 15 and 25. n(d) = 7 - d, and the shell has ceil(n(d)) layers.
TEST_CASE("The shell is the zone's inside it and steps down a layer at a time to the base's over the taper", "[ShellDepthField]")
{
    const auto field = build_on_slab({ zone(modifier(15., 25., 2., 6.), profile(3, 7, 5.)) });
    REQUIRE(field != nullptr);

    for (const double x : { 20., 16., 24. }) {
        CAPTURE(x);
        CHECK(top_layers(*field, x) == std::optional<size_t>(7));
    }
    // Midway between the steps, clear of the distance's error.
    for (const double d : { 0.5, 1.5, 2.5, 3.5 }) {
        CAPTURE(d);
        for (const double x : { 15. - d, 25. + d }) {
            CAPTURE(x);
            CHECK(top_layers(*field, x) == std::optional<size_t>(size_t(std::ceil(7. - d))));
        }
    }
    // Beyond the taper the zone has no opinion.
    for (const double x : { 5., 35. }) {
        CAPTURE(x);
        CHECK_FALSE(top_layers(*field, x).has_value());
    }
    // The modifier does not reach the bottom face, and the bottom shell is not on the Taper anyway.
    CHECK_FALSE(field->solid_layers(ShellSide::Bottom, Vec3d(20., 10., BOTTOM_Z), uniform_offsets(12)).has_value());
}

// A shell thickened through its minimum thickness alone: 3 layers to 3 layers of at least 1.4 mm, a 4 mm taper.
// T(d) = 1.4 - 0.35 d, and the shell has the layers k with k H < T(d), at least 3.
TEST_CASE("A shell thickened through its minimum thickness tapers through it", "[ShellDepthField]")
{
    const auto field = build_on_slab({ zone(modifier(15., 25., 2., 6.), { 3, 0., 3, 1.4, 5., H }) });
    REQUIRE(field != nullptr);
    CHECK(top_layers(*field, 20.) == std::optional<size_t>(7));
    // T = 1.31 and 0.875.
    CHECK(top_layers(*field, 14.75) == std::optional<size_t>(7));
    CHECK(top_layers(*field, 26.5) == std::optional<size_t>(5));
    // T = 0.525: still the 3 layers.
    CHECK(top_layers(*field, 12.5) == std::optional<size_t>(3));
}

// The zone takes the top shell away; its taper of 0.6 mm * 5 = 3 mm brings it back outside, n(d) = d.
TEST_CASE("A thinning zone has no shell inside and tapers up to the base's outside", "[ShellDepthField]")
{
    const auto field = build_on_slab({ zone(modifier(15., 25., 2., 6.), profile(3, 0, 5.)) });
    REQUIRE(field != nullptr);
    CHECK(top_layers(*field, 20.) == std::optional<size_t>(0));
    CHECK(top_layers(*field, 13.5) == std::optional<size_t>(2));
    CHECK(top_layers(*field, 26.5) == std::optional<size_t>(2));
    CHECK(top_layers(*field, 12.5) == std::optional<size_t>(3));
    CHECK_FALSE(top_layers(*field, 5.).has_value());
}

// Two zones whose tapers overlap, each compared with its own base: where a thickening and a thinning zone overlap the
// thicker shell wins, and where only thinning zones do, a layer stays in the shell only if all of them put it there.
TEST_CASE("Where zones overlap the thicker shell wins, and of thinning zones the thinnest", "[ShellDepthField]")
{
    struct Check { double x; size_t layers; };
    struct Variant { const char *name; double x0, x1; int layers; double y0, y1; std::vector<Check> checks; };
    const Variant variant = GENERATE(
        // A thickening zone over x = 15..25 with a 4 mm taper, n(d) = 7 - d, and a thinning one over x = 27..35 with a 3 mm
        // taper. At x = 25.5 the tapers overlap; at x = 28.5 the thickening taper reaches into the thinning zone. Past the
        // thickening taper, the thinning zone decides.
        Variant{ "a thickening and a thinning zone", 15., 25., 7, 27., 35., { { 25.5, 7 }, { 28.5, 4 }, { 31., 0 } } },
        // Two zones taking the shell away, over x = 10..20 and x = 23..30, with tapers of 3 mm, n(d) = d: n = 0.5 and 2.5,
        // then 2.5 and 0.5.
        Variant{ "two thinning zones", 10., 20., 0, 23., 30., { { 20.5, 1 }, { 22.5, 1 } } });
    CAPTURE(variant.name);

    const auto field = build_on_slab({ zone(modifier(variant.x0, variant.x1, 2., 6.), profile(3, variant.layers, 5.)),
                                       zone(modifier(variant.y0, variant.y1, 2., 6.), profile(3, 0, 5.)) });
    REQUIRE(field != nullptr);
    for (const Check &check : variant.checks) {
        CAPTURE(check.x);
        CHECK(top_layers(*field, check.x) == std::optional<size_t>(check.layers));
    }
}

// A modifier through the whole slab puts both faces in the zone. Only one side is on the Taper; the other has a taper
// ratio of 0, the step, and the field has no opinion on it.
TEST_CASE("The top and bottom profiles of a zone taper independently", "[ShellDepthField]")
{
    const bool top_tapers = GENERATE(true, false);
    CAPTURE(top_tapers);
    const ShellTaperProfile taper = profile(3, 7, 5.);
    const ShellTaperProfile hard = profile(3, 7, 0.);
    const auto field = build_on_slab({ zone(modifier(15., 25., -1., 5.), top_tapers ? taper : hard, top_tapers ? hard : taper) });
    REQUIRE(field != nullptr);

    const ShellSide tapered   = top_tapers ? ShellSide::Top : ShellSide::Bottom;
    const ShellSide fixed    = top_tapers ? ShellSide::Bottom : ShellSide::Top;
    const double    z_tapered = top_tapers ? TOP_Z : BOTTOM_Z;
    const double    z_fixed  = top_tapers ? BOTTOM_Z : TOP_Z;
    for (const double x : { 20., 12.5 }) {
        CAPTURE(x);
        CHECK(field->solid_layers(tapered, Vec3d(x, 10., z_tapered), uniform_offsets(12)) == std::optional<size_t>(x == 20. ? 7 : 5));
        CHECK_FALSE(field->solid_layers(fixed, Vec3d(x, 10., z_fixed), uniform_offsets(12)).has_value());
    }
    CHECK_THAT(field->deepest(tapered).layers, WithinAbs(7., 1e-9));
    CHECK_THAT(field->deepest(fixed).layers, WithinAbs(0., 1e-9));
}

TEST_CASE("A point further than the surface tolerance from the part has no shell", "[ShellDepthField]")
{
    const auto field = build_on_slab({ zone(modifier(15., 25., -1., 6.), profile(3, 7, 5.), profile(3, 7, 5.)) });
    REQUIRE(field != nullptr);
    REQUIRE(field->solid_layers(ShellSide::Top, Vec3d(20., 10., TOP_Z), uniform_offsets(12)).has_value());
    // The slab's middle is 2 mm from its faces, and the point above it 1 mm off the top face, both inside the
    // modifier; the tolerance is 0.5 mm.
    for (const Vec3d &p : { Vec3d(20., 10., 2.), Vec3d(20., 10., 5.) }) {
        CAPTURE(p.z());
        CHECK_FALSE(field->solid_layers(ShellSide::Top, p, uniform_offsets(12)).has_value());
        CHECK_FALSE(field->solid_layers(ShellSide::Bottom, p, uniform_offsets(12)).has_value());
    }
}

// The top layer, with layers of H below it: layer k is in the shell where n(d) = 7 - d > k, so the edge of level k lies
// 7 - k from the zone's edge, capped at the end of the taper, L = 4 mm. Levels 0 to 6 exist, as 7 layers is the most.
TEST_CASE("The shell levels of a layer nest and their edges follow the taper", "[ShellDepthField]")
{
    const auto field = build_on_slab({ zone(modifier(15., 25., 2., 6.), profile(3, 7, 5.)) });
    REQUIRE(field != nullptr);
    const BoundingBox      extents(Point::new_scale(0., 0.), Point::new_scale(40., 20.));
    const LayerShellLevels levels = make_layer_shell_levels(*field, extents, TOP_Z, uniform_offsets(11), uniform_offsets(11));
    const ShellLevels     &top    = levels.top;
    // The bottom shell is not on the Taper.
    CHECK(levels.bottom.empty());
    CHECK(levels.bottom.level.empty());

    REQUIRE_FALSE(top.empty());
    const auto reach = x_extent_at_middle(top.reach);
    REQUIRE(reach.has_value());
    CHECK_THAT(reach->first, WithinAbs(11., LEVEL_TOLERANCE));
    CHECK_THAT(reach->second, WithinAbs(29., LEVEL_TOLERANCE));

    REQUIRE(top.level.size() == 7);
    for (size_t k = 0; k < top.level.size(); ++ k) {
        CAPTURE(k);
        const double past_edge = std::min(4., 7. - double(k));
        const auto   extent    = x_extent_at_middle(top.level[k]);
        REQUIRE(extent.has_value());
        CHECK_THAT(extent->first, WithinAbs(15. - past_edge, LEVEL_TOLERANCE));
        CHECK_THAT(extent->second, WithinAbs(25. + past_edge, LEVEL_TOLERANCE));
        // Within the reach, and within the level before.
        CHECK(area_mm2(diff(top.level[k], top.reach)) < 1e-3);
        if (k > 0)
            CHECK(area_mm2(diff(top.level[k], top.level[k - 1])) < 1e-3);
        // Within the base's 3 layers, the whole reach: no gap against the stock shell outside it.
        if (k < 3)
            CHECK(area_mm2(diff(top.reach, top.level[k])) < 1e-3);
    }
    CHECK(top.at(7).empty());
}

// A thinning zone, 3 layers to none, under a bottom surface whose first layer is thinner than the rest, as a first
// layer of 0.2 mm under layers of 0.28 mm: L_s = 0.84 mm * 5 = 4.2 mm, n(d) = 3 d / L_s. Layer k is in the shell
// where n(d) > k, out to the end of the taper, d > 1.4 k, and never at k = 3, as stock outside the reach, though the
// 4th layer is 0.76 mm from the surface, within the base's depth of 0.84 mm.
TEST_CASE("The shell levels of a thinning zone follow its taper and match the base's at its end", "[ShellDepthField]")
{
    const auto field = build_on_slab({ zone(modifier(15., 25., -1., 2.), {}, profile(3, 0, 5., 0.28)) });
    REQUIRE(field != nullptr);
    const BoundingBox         extents(Point::new_scale(0., 0.), Point::new_scale(40., 20.));
    const std::vector<double> offsets { 0., 0.2, 0.48, 0.76, 1.04, 1.32 };
    const LayerShellLevels    levels = make_layer_shell_levels(*field, extents, BOTTOM_Z, offsets, offsets);
    const ShellLevels        &bottom = levels.bottom;
    CHECK(levels.top.empty());

    REQUIRE_FALSE(bottom.empty());
    const auto reach = x_extent_at_middle(bottom.reach);
    REQUIRE(reach.has_value());
    CHECK_THAT(reach->first, WithinAbs(15. - 4.2, LEVEL_TOLERANCE));
    CHECK_THAT(reach->second, WithinAbs(25. + 4.2, LEVEL_TOLERANCE));

    REQUIRE(bottom.level.size() == 3);
    for (size_t k = 0; k < bottom.level.size(); ++ k) {
        CAPTURE(k);
        // The levels lie on either side of the zone, out to the end of the taper.
        const double past_edge = 1.4 * double(k);
        const auto   left      = x_extent_at_middle(bottom.level[k], -100., 20.);
        const auto   right     = x_extent_at_middle(bottom.level[k], 20., 100.);
        REQUIRE(left.has_value());
        REQUIRE(right.has_value());
        CHECK_THAT(left->first, WithinAbs(reach->first, LEVEL_TOLERANCE));
        CHECK_THAT(left->second, WithinAbs(15. - past_edge, LEVEL_TOLERANCE));
        CHECK_THAT(right->first, WithinAbs(25. + past_edge, LEVEL_TOLERANCE));
        CHECK_THAT(right->second, WithinAbs(reach->second, LEVEL_TOLERANCE));
        CHECK(area_mm2(diff(bottom.level[k], bottom.reach)) < 1e-3);
        if (k > 0)
            CHECK(area_mm2(diff(bottom.level[k], bottom.level[k - 1])) < 1e-3);
    }
    CHECK(bottom.at(3).empty());
}

TEST_CASE("A modifier that does not reach the part's surface gives no shell depth field", "[ShellDepthField]")
{
    // Wholly inside the slab, and wholly above it.
    for (const indexed_triangle_set &mesh : { box_between({ 15., 5., 1. }, { 25., 15., 3. }), box_between({ 15., 5., 6. }, { 25., 15., 8. }) })
        CHECK(build_on_slab({ zone(mesh, profile(3, 7, 5.)) }) == nullptr);
    // A zone whose profiles change nothing.
    CHECK(build_on_slab({ zone(modifier(15., 25., 2., 6.), profile(3, 3, 5.), profile(3, 7, 0.)) }) == nullptr);
}

TEST_CASE("The shell depth is the layer count's depth, at least the minimum thickness, and none without layers", "[ShellDepthField]")
{
    CHECK_THAT(shell_depth(3, 0.4, 0.2), WithinAbs(0.6, 1e-9));
    CHECK_THAT(shell_depth(3, 1., 0.2), WithinAbs(1., 1e-9));
    CHECK_THAT(shell_depth(0, 1., 0.2), WithinAbs(0., 1e-9));
}

// From 5 layers to 2 layers of at least 1.4 mm: 1.0 mm to 1.4 mm deep, a taper of 0.4 mm * 10 = 4 mm. Interpolating n
// and T apart gives n(d) = 2 + 0.75 d and T(d) = 1.4 - 0.35 d, which at d = 2 is 3.5 layers and 0.7 mm: 4 layers, fewer
// than the 5 of both ends' shells at 0.2 mm layers (7 inside). The thinner end's 5 layers hold all along the taper.
TEST_CASE("A taper whose layers and thickness move in opposite directions never has fewer layers than its thinner end", "[ShellDepthField]")
{
    const ShellTaperProfile opposite { 5, 0., 2, 1.4, 10., H };
    REQUIRE(opposite.active());
    REQUIRE(opposite.thickens());

    const auto field = build_on_slab({ zone(modifier(15., 25., 2., 6.), opposite) });
    REQUIRE(field != nullptr);
    CHECK(top_layers(*field, 20.) == std::optional<size_t>(7));
    // d = 1 from the zone's edge, where T(d) = 1.05 mm alone has 6 layers, more than the 5 held.
    CHECK(top_layers(*field, 14.) == std::optional<size_t>(6));
    // d = 2 to 3, where the interpolated rule alone has 4 layers.
    for (const double x : { 13., 12.5, 27., 28. }) {
        CAPTURE(x);
        CHECK(top_layers(*field, x) == std::optional<size_t>(5));
    }
    // The rule itself, at t = 0.5.
    CHECK(opposite.at(2.).solid(4, 0.8));
    CHECK_FALSE(opposite.at(2.).solid(5, 1.));

    // The levels: layers 0 to 4 are in the shell over the whole reach, with no gap in the middle of the taper.
    const BoundingBox      extents(Point::new_scale(0., 0.), Point::new_scale(40., 20.));
    const LayerShellLevels levels = make_layer_shell_levels(*field, extents, TOP_Z, uniform_offsets(11), uniform_offsets(11));
    REQUIRE(levels.top.level.size() == 7);
    for (size_t k = 0; k < 5; ++ k) {
        CAPTURE(k);
        CHECK(area_mm2(diff(levels.top.reach, levels.top.level[k])) < 1e-3);
    }
}

// The base shell is 5 layers with a 0.4 mm minimum, the zone's 2 layers with a 1.4 mm minimum, under layers 0.28 mm
// apart: 5 layers at the taper's end, and inside the zone k < 2 or 0.28 k < 1.4, 5 layers too. The levels hold the
// thickness through the raster: where n(d) and T(d) alone give 4 layers mid-taper the 5 still hold.
TEST_CASE("The shell levels of a taper with a minimum thickness at the base count the layers at the end of the taper", "[ShellDepthField]")
{
    const ShellTaperProfile base_thick { 5, 0.4, 2, 1.4, 10., H };
    REQUIRE(base_thick.active());
    const auto field = build_on_slab({ zone(modifier(15., 25., 2., 6.), base_thick) });
    REQUIRE(field != nullptr);

    std::vector<double> offsets;
    for (size_t k = 0; k < 9; ++ k)
        offsets.emplace_back(0.28 * double(k));
    const BoundingBox      extents(Point::new_scale(0., 0.), Point::new_scale(40., 20.));
    const LayerShellLevels levels = make_layer_shell_levels(*field, extents, TOP_Z, offsets, offsets);
    const ShellLevels     &top    = levels.top;
    REQUIRE_FALSE(top.empty());
    REQUIRE(top.level.size() == 5);
    CHECK(top.at(5).empty());
    for (size_t k = 0; k < 5; ++ k) {
        CAPTURE(k);
        // The base's layers cover the whole reach, to the end of the taper, where stock takes over.
        CHECK(area_mm2(diff(top.reach, top.level[k])) < 1e-3);
        CHECK(area_mm2(diff(top.level[k], top.reach)) < 1e-3);
    }
}

// The ends' depths are compared at the nominal layer height, but the layers can be of another height (variable layer
// height, height ranges), where the ends can swap order. The floor is the layers both ends' rules put in the shell.
TEST_CASE("A taper holds the layers of both its ends at any layer height", "[ShellDepthField]")
{
    // The leading layers the rule puts in the shell, with layers 0.4 mm apart.
    const auto layers_at = [](const ShellRule &rule) {
        size_t k = 0;
        while (k < 20 && rule.solid(k, 0.4 * double(k)))
            ++ k;
        return k;
    };

    // Thickening at 0.2 mm: D0 = 1 mm, D1 = 1.4 mm, taper 4 mm. At 0.4 mm the zone's own rule has 4 layers, the base's 5.
    const ShellTaperProfile thickening { 5, 0., 2, 1.4, 10., H };
    REQUIRE(thickening.thickens());
    CHECK(layers_at(thickening.at(0.)) == 4);
    CHECK(layers_at(thickening.at(2.)) == 4);
    CHECK(layers_at(thickening.at(4.)) == 5);
    CHECK(layers_at(thickening.at(6.)) == 5);

    // Thinning at 0.2 mm: D0 = 1.4 mm, D1 = 1 mm, taper 4 mm. At 0.4 mm the base has 4 layers, the zone's own rule 5, and
    // the shell never steps down below the base's.
    const ShellTaperProfile thinning { 2, 1.4, 5, 0., 10., H };
    REQUIRE_FALSE(thinning.thickens());
    CHECK(layers_at(thinning.at(0.)) == 5);
    CHECK(layers_at(thinning.at(1.)) == 5);
    CHECK(layers_at(thinning.at(2.)) == 4);
    CHECK(layers_at(thinning.at(4.)) == 4);
    CHECK(layers_at(thinning.at(5.)) == 4);
}
