#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintBase.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/ShellDepthField.hpp"
#include "libslic3r/Surface.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "libslic3r/libslic3r.h"
#include <admesh/stl.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <initializer_list>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "test_helpers.hpp"

using namespace Slic3r;
using namespace Slic3r::Test;

namespace {

// Every setting the shell depths and the region keys depend on, so none of them rests on a default. 0.2 mm layers make the
// 2 mm tall parts of slice_parts_with_modifiers() 10 layers.
DynamicPrintConfig shell_config(const char *wall_generator = "arachne")
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "wall_generator",                      wall_generator },
        { "layer_height",                        0.2 },
        { "initial_layer_print_height",          0.2 },
        { "wall_loops",                          2 },
        { "sparse_infill_density",               "15%" },
        { "top_shell_layers",                    3 },
        { "top_shell_thickness",                 0.4 },
        { "bottom_shell_layers",                 3 },
        { "bottom_shell_thickness",              0.2 },
        { "ensure_vertical_shell_thickness",     "ensure_all" },
        { "wall_transition_taper_ratio",         10. },
        { "top_shell_transition_taper_ratio",    10. },
        { "bottom_shell_transition_taper_ratio", 10. },
    });
    return config;
}

DynamicPrintConfig part_config(std::initializer_list<ConfigBase::SetDeserializeItem> items)
{
    DynamicPrintConfig config;
    config.set_deserialize_strict(items);
    return config;
}

// A modifier deepening both shells to 5 layers, with the given further settings.
DynamicPrintConfig shell_modifier_config(std::initializer_list<ConfigBase::SetDeserializeItem> items)
{
    DynamicPrintConfig config = part_config({ { "top_shell_layers", 5 }, { "bottom_shell_layers", 5 } });
    config.set_deserialize_strict(items);
    return config;
}

// A modifier tapering both shells explicitly.
DynamicPrintConfig tapered_shells(std::initializer_list<ConfigBase::SetDeserializeItem> items = {})
{
    DynamicPrintConfig config = shell_modifier_config({ { "top_shell_transition", "taper" }, { "bottom_shell_transition", "taper" } });
    config.set_deserialize_strict(items);
    return config;
}

// One part, of the process's settings.
const std::vector<DynamicPrintConfig> one_part { DynamicPrintConfig() };

// The shell layers the regions of the print's first object are keyed to on the top (bottom), in increasing order.
std::vector<int> shell_bases(const Print &print, bool top)
{
    const PrintObject &object = *print.objects().front();
    std::vector<int>   out;
    for (size_t i = 0; i < object.num_printing_regions(); ++ i) {
        const TaperKey &key = object.printing_region(i).taper_key();
        if (const int base = top ? key.top_base_layers : key.bottom_base_layers; base >= 0)
            out.emplace_back(base);
    }
    std::sort(out.begin(), out.end());
    return out;
}

// The region of the print's first object whose config sets the given top shell layers.
const PrintRegion *region_with_top_shell_layers(const Print &print, int top_shell_layers)
{
    const PrintObject &object = *print.objects().front();
    for (size_t i = 0; i < object.num_printing_regions(); ++ i)
        if (object.printing_region(i).config().top_shell_layers.value == top_shell_layers)
            return &object.printing_region(i);
    return nullptr;
}


// One object of the given parts, in the frame they are given in, with the modifiers in the order given, sliced. part_configs,
// if given, has the settings of each part. `edit` may change the object before it is applied.
const PrintObject &slice_meshes_with_modifiers(Print &print, Model &model, const DynamicPrintConfig &config, std::vector<TriangleMesh> parts,
                                               const std::vector<ModifierBox> &modifiers, const std::vector<DynamicPrintConfig> &part_configs = {},
                                               const std::function<void(ModelObject&)> &edit = {})
{
    Test::init_print({ parts.front() }, print, model, config, nullptr, false);
    ModelObject *object = model.objects.front();
    for (size_t i = 1; i < parts.size(); ++ i)
        object->add_volume(std::move(parts[i]), ModelVolumeType::MODEL_PART, false);
    for (size_t i = 0; i < part_configs.size(); ++ i)
        object->volumes[i]->config.apply(part_configs[i]);
    add_modifiers(*object, modifiers);
    if (edit)
        edit(*object);
    print.apply(model, config);
    print.process();
    return *print.objects().front();
}

// Samples the solid infill of a sliced object, at points given in mm from the corner of its bounding box in XY.
struct ShellProbe
{
    const PrintObject &object;
    Point              origin;

    explicit ShellProbe(const PrintObject &object) : object(object)
    {
        BoundingBox box;
        for (const Layer *layer : object.layers())
            box.merge(get_extents(layer->lslices));
        origin = box.min;
    }

    Point at(double x, double y) const { return Point(origin.x() + scaled(x), origin.y() + scaled(y)); }
    // Whether any region fills the layer at p, with infill of a type passing `filter`, rather than walls or nothing.
    bool filled(size_t layer, const Point &p, bool (*filter)(const Surface &)) const
    {
        for (const LayerRegion *layerm : object.get_layer(int(layer))->regions())
            for (const Surface &surface : layerm->fill_surfaces.surfaces)
                if (filter(surface) && surface.expolygon.contains(p))
                    return true;
        return false;
    }
    bool inside(size_t layer, const Point &p) const { return this->filled(layer, p, [](const Surface &) { return true; }); }
    // Top, bottom, bridge or internal solid infill.
    bool solid(size_t layer, const Point &p) const { return this->filled(layer, p, [](const Surface &surface) { return surface.is_solid(); }); }
    // How many layers in a row are solid at (x, y), from the topmost (bottommost) layer filled there down (up). On a slope
    // the layers above (below) only wall the point.
    size_t top_depth(double x, double y = 10.) const
    {
        const Point p = this->at(x, y);
        int         l = int(object.layers().size()) - 1;
        while (l >= 0 && ! this->inside(size_t(l), p))
            -- l;
        size_t depth = 0;
        for (; l >= 0 && this->solid(size_t(l), p); -- l)
            ++ depth;
        return depth;
    }
    size_t bottom_depth(double x, double y = 10.) const
    {
        const Point p = this->at(x, y);
        size_t      l = 0;
        while (l < object.layers().size() && ! this->inside(l, p))
            ++ l;
        size_t depth = 0;
        for (; l < object.layers().size() && this->solid(l, p); ++ l)
            ++ depth;
        return depth;
    }
    // How far in mm the solid infill of a layer runs on along y = 10 from x, in the direction dir (+1 or -1).
    double solid_run(size_t layer, double x, double dir) const
    {
        double d = 0.;
        while (d < 20. && this->solid(layer, this->at(x + dir * d, 10.)))
            d += 0.05;
        return d;
    }
    // Where along y = 10 the solid infill of a layer ends, coming from `far` towards x = near; how far that is from near,
    // or 0 if there is none in between. Unlike solid_run() it does not stop at walls next to near.
    double solid_edge(size_t layer, double near, double far) const
    {
        const double dir = far > near ? 1. : -1.;
        for (double d = std::abs(far - near); d > 0.; d -= 0.05)
            if (this->solid(layer, this->at(near + dir * d, 10.)))
                return d;
        return 0.;
    }
};

// Number of walls a layer lays across its y = 0 side at x mm from its -X side: pieces of walls crossing a 0.02 mm wide
// strip from 1 mm outside the side to 3 mm inside it, pieces less than 0.1 mm apart counted as one wall.
size_t walls_across_side(const Layer &layer, double x)
{
    const BoundingBox part = get_extents(layer.lslices);
    const BoundingBox strip(Point(part.min.x() + scaled<coord_t>(x - 0.01), part.min.y() - scaled<coord_t>(1.)),
                            Point(part.min.x() + scaled<coord_t>(x + 0.01), part.min.y() + scaled<coord_t>(3.)));
    std::vector<coord_t> depths;
    for (const LayerRegion *region : layer.regions())
        for (const Polyline &piece : intersection_pl(region->perimeters.as_polylines(), strip.polygon()))
            depths.emplace_back((piece.first_point().y() + piece.last_point().y()) / 2);
    std::sort(depths.begin(), depths.end());
    size_t walls = 0;
    for (size_t i = 0; i < depths.size(); ++ i)
        if (i == 0 || depths[i] - depths[i - 1] > scaled<coord_t>(0.1))
            ++ walls;
    return walls;
}

// The fixture of the shell taper projection tests: a 60 x 20 x 4 mm strap, 20 layers of 0.2 mm, its top and bottom shells
// 3 layers with a 0.4 mm and 0.2 mm minimum, so 0.6 mm deep, and a modifier box over x = 25..35 through its whole height.
DynamicPrintConfig projection_config(const char *ensure_vertical_shell_thickness, const char *wall_generator = "arachne")
{
    DynamicPrintConfig config = shell_config(wall_generator);
    config.set_deserialize_strict({ { "ensure_vertical_shell_thickness", ensure_vertical_shell_thickness } });
    return config;
}

// A modifier over x = 25..35 setting a 7 layer (1.4 mm) top shell tapered with a taper ratio of 5: its taper runs
// (1.4 - 0.6) * 5 = 4 mm outside it, over which the shell steps from 7 layers down to 3, the layer k layers below the top
// in the shell out to 7 - k mm from the modifier.
ModifierBox top_taper_modifier(std::initializer_list<ConfigBase::SetDeserializeItem> items = { { "top_shell_layers", 7 } }, double z0 = -1.)
{
    DynamicPrintConfig config;
    config.set_deserialize_strict({ { "top_shell_transition", "taper" }, { "top_shell_transition_taper_ratio", 5. } });
    config.set_deserialize_strict(items);
    return { 25., 35., z0, 7., config };
}

// A w x d x h plate with a rectangular bore through it over x = bx0..bx1, y = by0..by1, as one closed mesh.
TriangleMesh plate_with_bore(float w, float d, float h, float bx0, float bx1, float by0, float by1)
{
    indexed_triangle_set its;
    // The outer corners, then the bore's, counter-clockwise from above, at z = 0 and then at z = h.
    const float xy[8][2] = { { 0.f, 0.f }, { w, 0.f }, { w, d }, { 0.f, d }, { bx0, by0 }, { bx1, by0 }, { bx1, by1 }, { bx0, by1 } };
    for (const float z : { 0.f, h })
        for (const auto &p : xy)
            its.vertices.emplace_back(p[0], p[1], z);
    const auto outer = [](int j, bool top) { return (j % 4) + (top ? 8 : 0); };
    const auto bore  = [](int j, bool top) { return 4 + (j % 4) + (top ? 8 : 0); };
    for (int j = 0; j < 4; ++ j) {
        // The top and the bottom, between the outline and the bore.
        its.indices.emplace_back(outer(j, true), outer(j + 1, true), bore(j + 1, true));
        its.indices.emplace_back(outer(j, true), bore(j + 1, true), bore(j, true));
        its.indices.emplace_back(outer(j, false), bore(j + 1, false), outer(j + 1, false));
        its.indices.emplace_back(outer(j, false), bore(j, false), bore(j + 1, false));
        // The outer sides, facing out, and the bore's, facing into the bore.
        its.indices.emplace_back(outer(j, false), outer(j + 1, false), outer(j + 1, true));
        its.indices.emplace_back(outer(j, false), outer(j + 1, true), outer(j, true));
        its.indices.emplace_back(bore(j + 1, false), bore(j, false), bore(j, true));
        its.indices.emplace_back(bore(j + 1, false), bore(j, true), bore(j + 1, true));
    }
    return TriangleMesh(std::move(its));
}

// Number of walls a layer lays across the line y = 10 between x0 and x1 mm, counted as walls_across_side() does.
size_t walls_across_line(const Layer &layer, double x0, double x1)
{
    const BoundingBox part = get_extents(layer.lslices);
    const BoundingBox strip(Point(part.min.x() + scaled<coord_t>(x0), part.min.y() + scaled<coord_t>(9.99)),
                            Point(part.min.x() + scaled<coord_t>(x1), part.min.y() + scaled<coord_t>(10.01)));
    std::vector<coord_t> positions;
    for (const LayerRegion *region : layer.regions())
        for (const Polyline &piece : intersection_pl(region->perimeters.as_polylines(), strip.polygon()))
            positions.emplace_back((piece.first_point().x() + piece.last_point().x()) / 2);
    std::sort(positions.begin(), positions.end());
    size_t walls = 0;
    for (size_t i = 0; i < positions.size(); ++ i)
        if (i == 0 || positions[i] - positions[i - 1] > scaled<coord_t>(0.1))
            ++ walls;
    return walls;
}

// One part, of the process's settings.

} // namespace

// The part has 3 top layers with a 0.4 mm minimum and 3 bottom layers with a 0.2 mm minimum; the modifier sets 5 of each. The key
// carries the part's shell, the modifier region keeps its own config, and its default shell is the part's.
TEST_CASE("A modifier with tapered shells is keyed to the shell of the region it modifies", "[Shells][ShellTaper]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    Print print;
    Model model;
    apply_parts_with_modifiers(print, model, shell_config(wall_generator), one_part, { modifier_box(15., 25., tapered_shells()) });
    const PrintRegion *modifier = region_with_top_shell_layers(print, 5);
    REQUIRE(modifier != nullptr);
    const TaperKey &key = modifier->taper_key();
    CHECK(key.top_base_layers == 3);
    CHECK_THAT(key.top_base_thickness, Catch::Matchers::WithinAbs(0.4, 1e-9));
    CHECK(key.bottom_base_layers == 3);
    CHECK_THAT(key.bottom_base_thickness, Catch::Matchers::WithinAbs(0.2, 1e-9));
    // The walls are not tapered.
    CHECK(key.wall_base == -1);
    CHECK_FALSE(modifier->has_wall_taper());
    CHECK(modifier->has_top_shell_taper());
    CHECK(modifier->has_bottom_shell_taper());
    CHECK(modifier->config().bottom_shell_layers.value == 5);

    const ShellCounts counts = modifier->shell_default_counts();
    CHECK(counts.top_layers == 3);
    CHECK_THAT(counts.top_thickness, Catch::Matchers::WithinAbs(0.4, 1e-9));
    CHECK(counts.bottom_layers == 3);
    CHECK_THAT(counts.bottom_thickness, Catch::Matchers::WithinAbs(0.2, 1e-9));
}

// Each shell transition keys only its own side, and a side that steps builds its own shell. Match walls follows the modifier's
// own wall thickness transition, whatever the wall generator, and an unset transition is Match walls.
TEST_CASE("Each shell transition keys only its own side, and Match walls follows the walls", "[Shells][ShellTaper]")
{
    struct Variant { const char *top; const char *bottom; const char *walls; bool top_tapered; bool bottom_tapered; };
    const Variant variant = GENERATE(Variant{ "taper", "default", "default", true, false },
                                     Variant{ "default", "taper", "taper", false, true },
                                     Variant{ "match_walls", "default", "taper", true, false },
                                     Variant{ "match_walls", "match_walls", "default", false, false },
                                     Variant{ nullptr, nullptr, "taper", true, true },
                                     Variant{ nullptr, nullptr, nullptr, false, false });
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(variant.top ? variant.top : "unset", variant.bottom ? variant.bottom : "unset", variant.walls ? variant.walls : "unset", wall_generator);

    DynamicPrintConfig modifier_config = shell_modifier_config({});
    if (variant.top != nullptr)
        modifier_config.set_deserialize_strict({ { "top_shell_transition", variant.top } });
    if (variant.bottom != nullptr)
        modifier_config.set_deserialize_strict({ { "bottom_shell_transition", variant.bottom } });
    if (variant.walls != nullptr)
        modifier_config.set_deserialize_strict({ { "wall_thickness_transition", variant.walls } });
    Print print;
    Model model;
    apply_parts_with_modifiers(print, model, shell_config(wall_generator), one_part, { modifier_box(15., 25., modifier_config) });
    CHECK(shell_bases(print, true) == (variant.top_tapered ? std::vector<int>{ 3 } : std::vector<int>{}));
    CHECK(shell_bases(print, false) == (variant.bottom_tapered ? std::vector<int>{ 3 } : std::vector<int>{}));

    const PrintRegion *modifier = region_with_top_shell_layers(print, 5);
    REQUIRE(modifier != nullptr);
    const ShellCounts counts = modifier->shell_default_counts();
    CHECK(counts.top_layers == (variant.top_tapered ? 3 : 5));
    CHECK(counts.bottom_layers == (variant.bottom_tapered ? 3 : 5));
    // The part is never keyed and builds its own shell.
    const PrintRegion *part = region_with_top_shell_layers(print, 3);
    REQUIRE(part != nullptr);
    CHECK(part->taper_key() == TaperKey{});
}

// A modifier that keeps the part's shell has no taper to make, so it is not keyed for shells and makes no region of its own.
TEST_CASE("A modifier with tapered shells that keeps the part's shell is not keyed for shells", "[Shells][ShellTaper]")
{
    Print print;
    Model model;
    apply_parts_with_modifiers(print, model, shell_config(), one_part,
                               { modifier_box(15., 25., part_config({ { "top_shell_transition", "taper" }, { "bottom_shell_transition", "taper" },
                                                                      { "sparse_infill_density", "40%" } })) });
    CHECK(shell_bases(print, true).empty());
    CHECK(shell_bases(print, false).empty());
}

// The same modifier config over parts with different shells would otherwise make one region, losing the shell the taper returns
// to on one of the parts.
TEST_CASE("A modifier with tapered shells over parts with different shells gets a region per part", "[Shells][ShellTaper]")
{
    Print print;
    Model model;
    apply_parts_with_modifiers(print, model, shell_config(),
        { part_config({ { "top_shell_layers", 3 }, { "bottom_shell_layers", 3 } }), part_config({ { "top_shell_layers", 4 }, { "bottom_shell_layers", 2 } }) },
        { modifier_box(15., 25., tapered_shells()) });
    CHECK(shell_bases(print, true) == std::vector<int>{ 3, 4 });
    CHECK(shell_bases(print, false) == std::vector<int>{ 2, 3 });
}

// A height range changing the part's top shell gives the modifier another taper there. The zone spans the object's whole height,
// so the modifier keeps the step on that side, with a warning, and keeps its taper on the other side. Its pieces in the height
// ranges then have the same config and key, so they share one region.
TEST_CASE("A modifier with tapered shells keeps the step on a side whose taper differs between height ranges", "[Shells][ShellTaper]")
{
    Print print;
    Model model;
    slice_parts_with_modifiers(print, model, shell_config(), one_part, { modifier_box(15., 25., tapered_shells()) },
                               [](ModelObject &object) {
                                   // Every layer range must carry a layer_height (see layer_height_profile_from_ranges).
                                   object.layer_config_ranges[{ 1., 2. }].assign_config(part_config({ { "top_shell_layers", 4 }, { "layer_height", 0.2 } }));
                               });
    CHECK(shell_bases(print, true).empty());
    CHECK(shell_bases(print, false) == std::vector<int>{ 3 });
    const std::string warnings = step_warnings(print, posPrepareInfill);
    CAPTURE(warnings);
    CHECK_THAT(warnings, Catch::Matchers::ContainsSubstring("keeps the step of its top shell"));
    CHECK_THAT(warnings, Catch::Matchers::ContainsSubstring("every height range"));
    CHECK_THAT(warnings, ! Catch::Matchers::ContainsSubstring("bottom shell"));
}

// Fuzzy skin painting copies the modifier's region, key included.
TEST_CASE("A fuzzy skin painted copy of a modifier region with a tapered shell keeps its key", "[Shells][ShellTaper]")
{
    DynamicPrintConfig config = shell_config();
    config.set_deserialize_strict({ { "fuzzy_skin", "external" } });
    Print print;
    Model model;
    apply_parts_with_modifiers(print, model, config, one_part, { modifier_box(15., 25., shell_modifier_config({ { "top_shell_transition", "taper" } })) },
                               [](ModelObject &object) {
                                   ModelVolume     &part = *object.volumes.front();
                                   TriangleSelector selector(part.mesh());
                                   selector.set_facet(0, EnforcerBlockerType::FUZZY_SKIN);
                                   part.fuzzy_skin_facets.set(selector);
                               });
    // The modifier's region and its fuzzy skin copy.
    CHECK(shell_bases(print, true) == std::vector<int>{ 3, 3 });
}

// The transitions only act set on a modifier: set in the process or on the part they key nothing.
TEST_CASE("The shell transitions set in the process or on a part key no region", "[Shells][ShellTaper]")
{
    const std::string where = GENERATE("process", "part");
    CAPTURE(where);

    const DynamicPrintConfig taper = part_config({ { "top_shell_transition", "taper" }, { "bottom_shell_transition", "taper" },
                                                   { "wall_thickness_transition", "taper" } });
    DynamicPrintConfig config = shell_config();
    if (where == "process")
        config.apply(taper);
    Print print;
    Model model;
    apply_parts_with_modifiers(print, model, config, { where == "part" ? taper : DynamicPrintConfig() }, { modifier_box(15., 25., shell_modifier_config({})) });
    CHECK(shell_bases(print, true).empty());
    CHECK(shell_bases(print, false).empty());
}

// The shell taper is applied when the shells are projected, so switching the transition or changing the taper ratio keeps the
// slices and re-keys the region.
TEST_CASE("Switching a modifier's shell transition or taper ratio re-keys it without reslicing", "[Shells][ShellTaper]")
{
    const bool        top    = GENERATE(true, false);
    const std::string change = GENERATE("default to taper", "taper to default", "taper ratio to 0", "walls to taper");
    CAPTURE(top, change);
    const char *transition_key = top ? "top_shell_transition" : "bottom_shell_transition";
    const char *taper_key      = top ? "top_shell_transition_taper_ratio" : "bottom_shell_transition_taper_ratio";

    const char *before = change == "default to taper" ? "default" : change == "walls to taper" ? "match_walls" : "taper";
    Print print;
    Model model;
    const DynamicPrintConfig config = shell_config();
    slice_parts_with_modifiers(print, model, config, one_part, { modifier_box(15., 25., shell_modifier_config({ { transition_key, before } })) });
    REQUIRE(print.objects().front()->is_step_done(posPrepareInfill));
    const bool tapered_before = std::string(before) == "taper";
    CHECK(shell_bases(print, top) == (tapered_before ? std::vector<int>{ 3 } : std::vector<int>{}));

    ModelVolume *modifier = model.objects.front()->volumes.back();
    REQUIRE(modifier->is_modifier());
    if (change == "default to taper")
        modifier->config.apply(part_config({ { transition_key, "taper" } }));
    else if (change == "taper to default")
        modifier->config.apply(part_config({ { transition_key, "default" } }));
    else if (change == "taper ratio to 0")
        modifier->config.apply(part_config({ { taper_key, 0. } }));
    else
        modifier->config.apply(part_config({ { "wall_thickness_transition", "taper" } }));
    print.apply(model, config);
    const bool tapered_after = change == "default to taper" || change == "walls to taper";
    CHECK(shell_bases(print, top) == (tapered_after ? std::vector<int>{ 3 } : std::vector<int>{}));
    CHECK(print.objects().front()->is_step_done(posSlice));
    CHECK_FALSE(print.objects().front()->is_step_done(posPrepareInfill));
}

// Spiral vase mode prints no top shell and a fixed bottom, so validation rejects a modifier with a tapered shell there.
TEST_CASE("Print validation rejects a modifier with a tapered shell in spiral vase mode", "[Shells][ShellTaper]")
{
    struct Variant { const char *key; const char *transition; bool spiral_mode; bool error; };
    const Variant variant = GENERATE(
        Variant{ "top_shell_transition",    "taper",   true,  true },
        Variant{ "bottom_shell_transition", "taper",   true,  true },
        Variant{ "top_shell_transition",    "default", true,  false },
        Variant{ "bottom_shell_transition", "default", true,  false },
        Variant{ "top_shell_transition",    "taper",   false, false },
        Variant{ "bottom_shell_transition", "taper",   false, false });
    CAPTURE(variant.key, variant.transition, variant.spiral_mode);

    // Resetting the extruder at each layer keeps relative extrusion from failing validation for its own reason.
    DynamicPrintConfig config = shell_config();
    config.set_deserialize_strict({ { "spiral_mode", variant.spiral_mode ? 1 : 0 }, { "layer_change_gcode", "G92 E0" } });
    Print print;
    Model model;
    apply_parts_with_modifiers(print, model, config, one_part, { modifier_box(15., 25., shell_modifier_config({ { variant.key, variant.transition } })) });

    std::vector<StringObjectException> warnings;
    const StringObjectException result = print.validate(&warnings);
    if (variant.error) {
        CHECK_THAT(result.string, Catch::Matchers::ContainsSubstring("tapered shell"));
        CHECK_THAT(result.string, Catch::Matchers::ContainsSubstring("can't be used with Spiral vase mode"));
        CHECK(result.opt_key == variant.key);
    } else {
        CHECK(result.string.empty());
    }
}

// In spiral vase mode the modifier is not keyed, and toggling the mode re-keys it.
TEST_CASE("Toggling spiral vase mode re-keys the region of a modifier with a tapered shell", "[Shells][ShellTaper]")
{
    DynamicPrintConfig config = shell_config();
    Print print;
    Model model;
    apply_parts_with_modifiers(print, model, config, one_part, { modifier_box(15., 25., shell_modifier_config({ { "top_shell_transition", "taper" } })) });
    CHECK(shell_bases(print, true) == std::vector<int>{ 3 });

    config.set_deserialize_strict({ { "spiral_mode", 1 } });
    print.apply(model, config);
    CHECK(shell_bases(print, true).empty());

    config.set_deserialize_strict({ { "spiral_mode", 0 } });
    print.apply(model, config);
    CHECK(shell_bases(print, true) == std::vector<int>{ 3 });
}

// A taper ratio of 0 keeps the step, which a warning says, unless the modifier does not change the shell. With Match walls the
// ratio is the wall's.
TEST_CASE("A modifier with a tapered shell and a taper ratio of 0 warns that it keeps the step", "[Shells][ShellTaper]")
{
    const bool   top          = GENERATE(true, false);
    const bool   match_walls  = GENERATE(false, true);
    const double taper_ratio  = GENERATE(0., 5.);
    const int    shell_layers = GENERATE(3, 5);
    CAPTURE(top, match_walls, taper_ratio, shell_layers);

    DynamicPrintConfig modifier_config = part_config({ { top ? "top_shell_layers" : "bottom_shell_layers", shell_layers } });
    if (match_walls)
        modifier_config.set_deserialize_strict({ { "wall_thickness_transition", "taper" }, { "wall_transition_taper_ratio", taper_ratio } });
    else
        modifier_config.set_deserialize_strict({ { top ? "top_shell_transition" : "bottom_shell_transition", "taper" },
                                                 { top ? "top_shell_transition_taper_ratio" : "bottom_shell_transition_taper_ratio", taper_ratio } });
    Print print;
    Model model;
    slice_parts_with_modifiers(print, model, shell_config(), one_part, { modifier_box(15., 25., modifier_config) });
    const std::string warnings = step_warnings(print, posPrepareInfill);
    CAPTURE(warnings);
    if (taper_ratio == 0. && shell_layers != 3) {
        CHECK_THAT(warnings, Catch::Matchers::ContainsSubstring(std::string("keeps the step of its ") + (top ? "top" : "bottom") + " shell"));
        CHECK_THAT(warnings, Catch::Matchers::ContainsSubstring("taper ratio above 0"));
    } else {
        CHECK(warnings.empty());
    }
}


// The part is 20 x 20 x 2 mm, 10 layers of 0.2 mm, its top shell 3 layers with a 0.4 mm minimum (0.6 mm); the modifier
// over x = 15..25 sets 5 layers (1 mm) with a taper ratio of 10, so the taper runs 4 mm across the top face from x = 15,
// over which the shell steps from 5 layers down to 3.
TEST_CASE("The shell depth field of a print follows a modifier with a tapered top shell", "[Shells][ShellTaper]")
{
    Print print;
    Model model;
    slice_parts_with_modifiers(print, model, shell_config(), one_part,
                               { modifier_box(15., 25., shell_modifier_config({ { "top_shell_transition", "taper" } })) });
    const PrintObject &object = *print.objects().front();
    REQUIRE(object.layers().size() == 10);
    const auto field = build_shell_depth_field(object);
    REQUIRE(field != nullptr);

    // The part's corner in the frame the layers were sliced in.
    const Layer      &top     = *object.layers().back();
    const BoundingBox extents = get_extents(top.lslices);
    const double      x0 = unscaled(extents.min.x()), y0 = unscaled(extents.min.y());
    const std::vector<double> offsets { 0., 0.2, 0.4, 0.6, 0.8, 1., 1.2 };
    auto layers = [&](double x) { return field->solid_layers(ShellSide::Top, Vec3d(x0 + x, y0 + 10., top.slice_z), offsets); };
    CHECK(layers(17.5) == std::optional<size_t>(5));
    // 1 and 3 mm into the taper: n = 4.5 and 3.5.
    CHECK(layers(14.) == std::optional<size_t>(5));
    CHECK(layers(12.) == std::optional<size_t>(4));
    CHECK_FALSE(layers(5.).has_value());
    CHECK_FALSE(field->solid_layers(ShellSide::Bottom, Vec3d(x0 + 17.5, y0 + 10., object.layers().front()->slice_z), offsets).has_value());

    // Under the top layer the shell reaches 5 layers down inside the zone.
    const std::vector<LayerShellLevels> levels = make_shell_levels(*field, object);
    REQUIRE(levels.size() == 10);
    CHECK(levels.back().top.level.size() == 5);
    CHECK(levels.back().bottom.empty());
}

// Layers of 0.28 mm over a first layer of 0.2 mm, so the bottom layers lie 0, 0.2, 0.48, 0.76, 1.04 and 1.32 mm above the
// bed, and the part's bottom shell is 3 layers without a minimum thickness. A modifier over x = 15..25 tapered sets
// 1 layer or 5, and its taper is 3 * 0.28 - 0.28 = 0.56 mm * 10 = 5.6 mm long either way. On the bed layer, the shell is
// the modifier's inside the zone and steps towards the part's 3 layers across the taper. Counted as stock counts them,
// by layer: a depth in mm compared with the real layer heights would put one more layer in, 2 or 6 inside the zone,
// and 4 at the end of the thinning taper.
TEST_CASE("The bottom shell levels of a print with a thinner first layer count layers as stock does", "[Shells][ShellTaper]")
{
    const int layers = GENERATE(1, 5);
    CAPTURE(layers);

    DynamicPrintConfig config = shell_config();
    config.set_deserialize_strict({ { "layer_height", 0.28 }, { "initial_layer_print_height", 0.2 }, { "bottom_shell_thickness", 0. } });
    Print print;
    Model model;
    slice_parts_with_modifiers(print, model, config, one_part,
                               { modifier_box(15., 25., shell_modifier_config({ { "bottom_shell_layers", layers }, { "bottom_shell_transition", "taper" } })) });
    const PrintObject &object = *print.objects().front();
    REQUIRE(object.layers().size() >= 6);
    REQUIRE_THAT(object.layers()[0]->height, Catch::Matchers::WithinAbs(0.2, 1e-6));
    REQUIRE_THAT(object.layers()[1]->height, Catch::Matchers::WithinAbs(0.28, 1e-6));
    const auto field = build_shell_depth_field(object);
    REQUIRE(field != nullptr);

    const std::vector<LayerShellLevels> levels = make_shell_levels(*field, object);
    const ShellLevels                  &bottom = levels.front().bottom;
    REQUIRE_FALSE(bottom.empty());
    // As many levels as the thicker of the two shells.
    CHECK(bottom.level.size() == size_t(std::max(layers, 3)));

    // The levels at a point of the bed layer, in the frame the layers were sliced in.
    const BoundingBox extents = get_extents(object.layers().front()->lslices);
    const double      x0 = unscaled(extents.min.x()), y0 = unscaled(extents.min.y());
    auto levels_at = [&bottom, y0](double x) {
        const Point p = Point::new_scale(x, y0 + 10.);
        size_t      k = 0;
        while (k < bottom.level.size() && contains(bottom.level[k], p))
            ++ k;
        return k;
    };
    CHECK(levels_at(x0 + 17.5) == size_t(layers));
    // Just inside where the taper ends, about 5 mm from the zone, n = 2.8 or 3.2: thinning, the part's 3 layers; thickening,
    // the last step of 4.
    const BoundingBox reach = get_extents(bottom.reach);
    REQUIRE_THAT(unscaled(reach.min.x()) - x0, Catch::Matchers::WithinAbs(15. - 5.6, 0.55));
    CHECK(levels_at(unscaled(reach.min.x()) + 0.6) == size_t(layers < 3 ? 3 : 4));
}

// Two modifiers with the same config, which sets the top shell minimum, over parts with a top shell minimum of 0.4 and
// 0.8 mm: tapered they are keyed apart into two regions, each tapering to its own part's shell, on Default they share one.
TEST_CASE("Modifiers with a tapered top shell over parts with different shell thickness get a region per part", "[Shells][ShellTaper]")
{
    const std::vector<DynamicPrintConfig> parts { part_config({ { "top_shell_thickness", 0.4 } }), part_config({ { "top_shell_thickness", 0.8 } }) };
    auto modifiers = [](const char *transition) {
        const DynamicPrintConfig config = shell_modifier_config({ { "top_shell_thickness", 0.4 }, { "top_shell_transition", transition },
                                                                         { "bottom_shell_transition", transition } });
        return std::vector<ModifierBox>{ modifier_box(5., 15., config), modifier_box(25., 35., config) };
    };
    Print step_print, taper_print;
    Model step_model, taper_model;
    apply_parts_with_modifiers(step_print, step_model, shell_config(), parts, modifiers("default"));
    apply_parts_with_modifiers(taper_print, taper_model, shell_config(), parts, modifiers("taper"));

    // The regions of the modifiers, by their top shell count of 5, and the top shell minimum each is keyed to.
    auto modifier_regions = [](const Print &print) {
        const PrintObject  &object = *print.objects().front();
        std::vector<double> top_base_thicknesses;
        for (size_t i = 0; i < object.num_printing_regions(); ++ i)
            if (object.printing_region(i).config().top_shell_layers.value == 5)
                top_base_thicknesses.emplace_back(object.printing_region(i).taper_key().top_base_thickness);
        std::sort(top_base_thicknesses.begin(), top_base_thicknesses.end());
        return top_base_thicknesses;
    };
    CHECK(modifier_regions(step_print).size() == 1);
    const std::vector<double> taper_regions = modifier_regions(taper_print);
    REQUIRE(taper_regions.size() == 2);
    CHECK_THAT(taper_regions[0], Catch::Matchers::WithinAbs(0.4, 1e-9));
    CHECK_THAT(taper_regions[1], Catch::Matchers::WithinAbs(0.8, 1e-9));
}

// The tests below run on both shell projections: discover_vertical_shells() at ensure_all, discover_horizontal_shells()
// otherwise. See projection_config() and top_taper_modifier() for the fixture.

// Stock builds the modifier's 7 layers under it too, but not the taper: just outside the modifier, where n = 6.75, the
// shell is still 7 layers deep. Well beyond the 4 mm taper it is the strap's 3.
TEST_CASE("A modifier with a tapered top shell deepens the shell under it and tapers it back outside", "[Shells][ShellTaper]")
{
    const char *ensure_vertical_shell_thickness = GENERATE("ensure_all", "none");
    const char *wall_generator                  = GENERATE("classic", "arachne");
    CAPTURE(ensure_vertical_shell_thickness, wall_generator);

    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config(ensure_vertical_shell_thickness, wall_generator),
                                                            { make_cube(60., 20., 4.) }, { top_taper_modifier() });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    CHECK(probe.top_depth(30.) == 7);
    // Next to the modifier the layer under the shell can be solid too, where its infill meets the modifier region's.
    CHECK(probe.top_depth(35.25) >= 7);
    CHECK(probe.top_depth(24.75) >= 7);
    CHECK(probe.top_depth(45.) == 3);
    CHECK(probe.top_depth(15.) == 3);
}

// The layer k layers below the top is in the shell out to 7 - k mm from the modifier, on both sides of it, to within the
// 0.5 mm grid the field is sampled on. The deepest of them, 6 layers down, lies over sparse infill: bridge_over_infill()
// turns it into an internal bridge and widens it to anchor it, so it is only checked to reach its level.
// The same holds with the modifier's 1.4 mm deep shell set as a minimum thickness over 3 layers: with the strap's
// minimum at 0.6 mm, its 3 layers' depth, the two rules then agree at every point of the taper.
TEST_CASE("Across the taper of a modifier with a tapered top shell the shell steps down one layer per taper length", "[Shells][ShellTaper]")
{
    const char       *ensure_vertical_shell_thickness = GENERATE("ensure_all", "none");
    const std::string modifier_shell                  = GENERATE("7 layers", "1.4 mm minimum");
    CAPTURE(ensure_vertical_shell_thickness, modifier_shell);

    DynamicPrintConfig config = projection_config(ensure_vertical_shell_thickness);
    config.set_deserialize_strict({ { "top_shell_thickness", 0.6 } });
    const ModifierBox modifier = modifier_shell == "7 layers" ? top_taper_modifier() :
                                                                top_taper_modifier({ { "top_shell_layers", 3 }, { "top_shell_thickness", 1.4 } });
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, config, { make_cube(60., 20., 4.) }, { modifier });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    CHECK(probe.top_depth(30.) == 7);
    CHECK(probe.top_depth(45.) == 3);

    const double grid = 0.5;
    for (size_t k = 3; k <= 6; ++ k) {
        const size_t layer    = object.layers().size() - 1 - k;
        const double expected = 7. - double(k);
        CAPTURE(k);
        const double right = probe.solid_run(layer, 35., 1.);
        const double left  = probe.solid_run(layer, 25., -1.);
        CHECK(right > expected - grid);
        CHECK(left > expected - grid);
        if (k < 6) {
            CHECK(right < expected + grid);
            CHECK(left < expected + grid);
        }
    }
    // Below the shell, nothing outside the modifier.
    CHECK(probe.solid_run(object.layers().size() - 8, 35., 1.) < grid);
}

// A modifier with no top shell tapered: no solid layer under its top, and outside it the shell tapers from none to the
// strap's 3 layers over (0.6 - 0) * 5 = 3 mm, n = d / 1 mm. The top layer itself stays the strap's own top surface.
TEST_CASE("A modifier with a tapered top shell thinning the shell to none tapers it back outside", "[Shells][ShellTaper]")
{
    const char *ensure_vertical_shell_thickness = GENERATE("ensure_all", "none");
    CAPTURE(ensure_vertical_shell_thickness);

    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config(ensure_vertical_shell_thickness), { make_cube(60., 20., 4.) },
                                                            { top_taper_modifier({ { "top_shell_layers", 0 } }) });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    const size_t top = object.layers().size() - 1;
    CHECK_FALSE(probe.solid(top - 1, probe.at(30., 10.)));
    CHECK_FALSE(probe.solid(top - 2, probe.at(30., 10.)));
    CHECK(probe.top_depth(45.) == 3);
    CHECK(probe.top_depth(15.) == 3);
    // Half a millimetre out, n = 0.5: the top layer only. Stock has the strap's 3 layers right up to the modifier.
    CHECK(probe.top_depth(35.5) < 3);
    CHECK(probe.top_depth(24.5) < 3);
    // Layer 1 below the top is in the shell from 1 mm out, so from x = 39 it runs 3 mm towards the modifier, to within the
    // 0.5 mm grid the field is sampled on. Layer 2, from 2 mm out, lies over sparse infill, and bridge_over_infill() widens
    // it to anchor it, so it is not checked here.
    CHECK_THAT(probe.solid_run(top - 1, 39., -1.), Catch::Matchers::WithinAbs(3., 0.5));
    CHECK_THAT(probe.solid_run(top - 1, 21., 1.), Catch::Matchers::WithinAbs(3., 0.5));
}

// The bottom shell mirrors the top: a 7 layer bottom shell tapered deepens the 3 layers of the strap's bottom under
// the modifier and tapers back outside it, over the bed and over an overhang alike. For the overhang, the strap stands
// 2 mm up on a 10 mm wide pillar at x = 0..10, so its bottom is bridged from x = 10 on.
TEST_CASE("A modifier with a tapered bottom shell deepens the bottom shell under it and tapers it back outside", "[Shells][ShellTaper]")
{
    const char       *ensure_vertical_shell_thickness = GENERATE("ensure_all", "none");
    const std::string bottom                          = GENERATE("on the bed", "overhanging");
    CAPTURE(ensure_vertical_shell_thickness, bottom);

    std::vector<TriangleMesh> parts;
    if (bottom == "on the bed")
        parts.emplace_back(make_cube(60., 20., 4.));
    else {
        parts.emplace_back(make_cube(10., 20., 2.));
        TriangleMesh strap = make_cube(60., 20., 4.);
        strap.translate(0.f, 0.f, 2.f);
        parts.emplace_back(std::move(strap));
    }
    const ModifierBox modifier { 25., 35., -1., 7., part_config({ { "bottom_shell_layers", 7 }, { "bottom_shell_transition", "taper" },
                                                                   { "bottom_shell_transition_taper_ratio", 5. } }) };
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config(ensure_vertical_shell_thickness), std::move(parts), { modifier });
    REQUIRE(object.layers().size() == (bottom == "on the bed" ? 20 : 30));
    const ShellProbe probe(object);
    CHECK(probe.bottom_depth(30.) == 7);
    CHECK(probe.bottom_depth(35.25) >= 7);
    CHECK(probe.bottom_depth(24.75) >= 7);
    CHECK(probe.bottom_depth(45.) == 3);
    CHECK(probe.bottom_depth(15.) == 3);
}

// Two 30 x 20 x 4 mm parts side by side, the second with a 2 layer top shell, and the modifier of top_taper_modifier() moved
// to x = 18..28 on the first. Its taper reaches 2 mm into the second part, where the layer k layers down would be in the
// shell out to 7 - k mm from the modifier, so 5 layers deep 0.5 mm in. The zone tapers only the shell of its own part: the
// second keeps its 2 layers.
TEST_CASE("A modifier with a tapered top shell leaves the shell of another part within its taper alone", "[Shells][ShellTaper]")
{
    const char *ensure_vertical_shell_thickness = GENERATE("ensure_all", "none");
    CAPTURE(ensure_vertical_shell_thickness);

    TriangleMesh second = make_cube(30., 20., 4.);
    second.translate(30., 0., 0.);
    ModifierBox modifier = top_taper_modifier();
    modifier.x0          = 18.;
    modifier.x1          = 28.;
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config(ensure_vertical_shell_thickness),
                                                            { make_cube(30., 20., 4.), std::move(second) }, { modifier },
                                                            { DynamicPrintConfig(), part_config({ { "top_shell_layers", 2 }, { "top_shell_thickness", 0. } }) });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    CHECK(probe.top_depth(23.) == 7);
    CHECK(probe.top_depth(29.) >= 5);
    CHECK(probe.top_depth(31.) == 2);
    CHECK(probe.top_depth(45.) == 2);
}

// A modifier nested in another one tapers back to the outer modifier's shell. The strap has 3 top layers, the outer modifier
// over x = 15..45 sets 5 with the Default transition, and the inner one over x = 25..35 sets 7 tapered with a ratio of 5:
// its taper runs (1.4 - 1.0) * 5 = 2 mm, over which the shell steps from 7 layers to the outer modifier's 5, so 1.5 mm
// out it is 7 - 2 * 0.75 = 5.5 layers: the layer 5 below the top is still solid there. The one below it lies over sparse
// infill, and bridge_over_infill() widens it to anchor it, so it is not checked. Beyond the taper the outer modifier's 5
// hold, and outside that the strap's 3.
TEST_CASE("A modifier nested in another one tapers its top shell back to the outer modifier's", "[Shells][ShellTaper]")
{
    const char *ensure_vertical_shell_thickness = GENERATE("ensure_all", "none");
    CAPTURE(ensure_vertical_shell_thickness);

    DynamicPrintConfig outer_config;
    outer_config.set_deserialize_strict({ { "top_shell_layers", 5 }, { "top_shell_transition", "default" } });
    const ModifierBox outer { 15., 45., -1., 7., outer_config };
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config(ensure_vertical_shell_thickness), { make_cube(60., 20., 4.) },
                                                            { outer, top_taper_modifier() });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    const size_t top = object.layers().size() - 1;
    CHECK(probe.top_depth(30.) == 7);
    CHECK(probe.solid(top - 5, probe.at(36.5, 10.)));
    CHECK(probe.solid(top - 5, probe.at(23.5, 10.)));
    CHECK(probe.top_depth(40.) == 5);
    CHECK(probe.top_depth(20.) == 5);
    CHECK(probe.top_depth(52.) == 3);
}

// Two parts with different shells, each with its own modifier tapering its top shell, far apart in XY but at the same height.
// The second part has 2 top layers and no minimum. The first part's modifier over x = 18..28 tapers 7 layers back to its 3
// over 4 mm, which crosses onto the second part from x = 30; the second part's modifier over x = 50..58 tapers 7 layers back
// to its 2 over (1.4 - 0.4) * 5 = 5 mm. Neither taper reaches the other part's shell.
TEST_CASE("Modifiers tapering the top shells of two parts each leave the other part's shell alone", "[Shells][ShellTaper]")
{
    const char *ensure_vertical_shell_thickness = GENERATE("ensure_all", "none");
    CAPTURE(ensure_vertical_shell_thickness);

    TriangleMesh second = make_cube(30., 20., 4.);
    second.translate(30., 0., 0.);
    ModifierBox first_modifier = top_taper_modifier();
    first_modifier.x0          = 18.;
    first_modifier.x1          = 28.;
    ModifierBox second_modifier = top_taper_modifier();
    second_modifier.x0          = 50.;
    second_modifier.x1          = 58.;
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config(ensure_vertical_shell_thickness),
                                                            { make_cube(30., 20., 4.), std::move(second) }, { first_modifier, second_modifier },
                                                            { DynamicPrintConfig(), part_config({ { "top_shell_layers", 2 }, { "top_shell_thickness", 0. } }) });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    CHECK(probe.top_depth(23.) == 7);
    CHECK(probe.top_depth(31.) == 2);
    CHECK(probe.top_depth(40.) == 2);
    CHECK(probe.top_depth(54.) == 7);
    CHECK(probe.top_depth(5.) == 3);
}

// With interface shells each region builds the shell under its own top surfaces. The modifier over x = 25..35 ends 2 mm below
// the strap's top, and its 7 tapered top layers lie under its own top face at z = 2, inside the strap and out of reach of the
// strap's surface, so they are the modifier's, as with the Default transition: layers 3 to 9, not only the strap's 3.
TEST_CASE("With interface shells a modifier with a tapered top shell keeps its own shell under its top inside the part", "[Shells][ShellTaper]")
{
    const char *ensure_vertical_shell_thickness = GENERATE("ensure_all", "none");
    CAPTURE(ensure_vertical_shell_thickness);

    DynamicPrintConfig config = projection_config(ensure_vertical_shell_thickness);
    config.set_deserialize_strict({ { "interface_shells", 1 } });
    ModifierBox modifier = top_taper_modifier();
    modifier.z1          = 2.;
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, config, { make_cube(60., 20., 4.) }, { modifier });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    for (size_t layer = 3; layer <= 9; ++ layer) {
        CAPTURE(layer);
        CHECK(probe.solid(layer, probe.at(30., 10.)));
    }
    CHECK(probe.top_depth(30.) == 3);
}

// A modifier whose top shell differs from the strap's but is as deep at the nominal 0.2 mm layer height, 4 layers against the
// strap's 3 with a 0.8 mm minimum, has no top taper: it keeps its own top shell, as with the Default transition, whatever the
// layers. Over a height range of 0.1 mm layers at the top that is 4 layers under the modifier, where the strap's rule gives 8.
// Its bottom shell tapers, so the object has shell taper levels.
TEST_CASE("A modifier with a tapered top shell as deep as its part's keeps its own top shell", "[Shells][ShellTaper]")
{
    DynamicPrintConfig config = projection_config("none");
    config.set_deserialize_strict({ { "top_shell_thickness", 0.8 } });
    ModifierBox modifier = top_taper_modifier({ { "top_shell_layers", 4 }, { "top_shell_thickness", 0. }, { "bottom_shell_layers", 5 },
                                                { "bottom_shell_transition", "taper" } });
    DynamicPrintConfig range_config;
    range_config.set_deserialize_strict({ { "layer_height", 0.1 } });
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, config, { make_cube(60., 20., 4.) }, { modifier }, {},
                                                            [&range_config](ModelObject &object) { object.layer_config_ranges[{ 2., 4. }].assign_config(range_config); });
    REQUIRE(object.layers().size() == 30);
    const ShellProbe probe(object);
    CHECK(probe.top_depth(30.) == 4);
    CHECK(probe.top_depth(5.) == 8);
    CHECK(probe.bottom_depth(30.) == 5);
}

// The modifier covers only the top 2 layers of the strap, so its region does not reach down the 7 layers of its shell.
// The shell is defined on the surface, so the zone still gives 7 layers under its top: on the ensure_all projection
// because it projects the surfaces of every region, on the other one because the other regions' surfaces within the
// reach are projected too.
TEST_CASE("A modifier with a tapered top shell shorter than its shell still gives its depth under its top", "[Shells][ShellTaper]")
{
    const char *ensure_vertical_shell_thickness = GENERATE("ensure_all", "none");
    CAPTURE(ensure_vertical_shell_thickness);

    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config(ensure_vertical_shell_thickness), { make_cube(60., 20., 4.) },
                                                            { top_taper_modifier({ { "top_shell_layers", 7 } }, 3.55) });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    CHECK(probe.top_depth(30.) == 7);
    CHECK(probe.top_depth(35.25) >= 7);
    CHECK(probe.top_depth(45.) == 3);
}

// A wedge, its top sloping up from 1 mm at y = 0 to 4 mm at y = 20, so the sloped face drops a 0.2 mm layer every 1.33 mm.
// The modifier's zone covers its slope over x = 25..35. Under the slope the shell is the modifier's 7 layers in the zone,
// tapers across the taper, and is what the wedge gets without the modifier well beyond it. Counted from the topmost layer
// filled at a point, which on a slope may lie under the walls of the layer above, so one layer short of the shell.
TEST_CASE("A modifier with a tapered top shell on a slope deepens the shell under the slope", "[Shells][ShellTaper]")
{
    const char *ensure_vertical_shell_thickness = GENERATE("ensure_all", "none");
    CAPTURE(ensure_vertical_shell_thickness);

    auto wedge = []() {
        indexed_triangle_set its = its_make_cube(60., 20., 4.);
        for (stl_vertex &v : its.vertices)
            if (v.y() == 0.f && v.z() == 4.f)
                v.z() = 1.f;
        return TriangleMesh(std::move(its));
    };
    const DynamicPrintConfig config = projection_config(ensure_vertical_shell_thickness);
    Print plain_print, print;
    Model plain_model, model;
    const PrintObject &plain  = slice_meshes_with_modifiers(plain_print, plain_model, config, { wedge() }, {});
    const PrintObject &object = slice_meshes_with_modifiers(print, model, config, { wedge() }, { top_taper_modifier() });
    const ShellProbe   plain_probe(plain);
    const ShellProbe   probe(object);
    for (const double y : { 6., 10., 14. }) {
        CAPTURE(y);
        CHECK(plain_probe.top_depth(30., y) <= 4);
        CHECK(probe.top_depth(30., y) >= 6);
        CHECK(probe.top_depth(10., y) == plain_probe.top_depth(10., y));
        CHECK(probe.top_depth(50., y) == plain_probe.top_depth(50., y));
        // 3 mm into the taper, n = 4.
        CHECK(probe.top_depth(38., y) > plain_probe.top_depth(38., y));
        CHECK(probe.top_depth(38., y) < probe.top_depth(30., y));
    }
}

// A region with no top shell layers has no top shell to anchor, so on an object that also has a shell taper zone it still gets
// nothing under its top surfaces outside the reach. The step is at x = 10, 15 mm from the modifier and well beyond its
// taper; the top of the lower part at layer 9 would otherwise get a ring of solid infill at the foot of the step. Only
// the ensure_all projection adds such an anchor.
TEST_CASE("A region without top shell layers gets no anchor outside the reach of a shell taper zone", "[Shells][ShellTaper]")
{
    DynamicPrintConfig config = projection_config("ensure_all");
    config.set_deserialize_strict({ { "top_shell_layers", 0 }, { "top_shell_thickness", 0. } });
    auto parts = []() {
        TriangleMesh step = make_cube(10., 20., 2.);
        step.translate(0.f, 0.f, 2.f);
        return std::vector<TriangleMesh>{ make_cube(60., 20., 2.), std::move(step) };
    };
    Print plain_print, print;
    Model plain_model, model;
    const PrintObject &plain  = slice_meshes_with_modifiers(plain_print, plain_model, config, parts(), {});
    const PrintObject &object = slice_meshes_with_modifiers(print, model, config, parts(), { top_taper_modifier() });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe plain_probe(plain);
    const ShellProbe probe(object);
    const Point      foot = probe.at(9.8, 10.);
    CHECK_FALSE(plain_probe.solid(9, plain_probe.at(9.8, 10.)));
    CHECK_FALSE(probe.solid(9, foot));
}

// The bottom side of the same: a 4 mm strap stands 2 mm up on a pillar at x = 0..10 and has no bottom shell layers, and a
// modifier deepening the bottom shell to 7 layers tapered over x = 25..35 is 15 mm away. The bottom of the strap
// at layer 10 would otherwise get a ring of solid infill over the edge of the pillar.
TEST_CASE("A region without bottom shell layers gets no anchor outside the reach of a shell taper zone", "[Shells][ShellTaper]")
{
    DynamicPrintConfig config = projection_config("ensure_all");
    config.set_deserialize_strict({ { "bottom_shell_layers", 0 }, { "bottom_shell_thickness", 0. } });
    auto parts = []() {
        TriangleMesh strap = make_cube(60., 20., 4.);
        strap.translate(0.f, 0.f, 2.f);
        return std::vector<TriangleMesh>{ make_cube(10., 20., 2.), std::move(strap) };
    };
    const ModifierBox modifier { 25., 35., -1., 7., part_config({ { "bottom_shell_layers", 7 }, { "bottom_shell_transition", "taper" },
                                                                   { "bottom_shell_transition_taper_ratio", 5. } }) };
    Print plain_print, print;
    Model plain_model, model;
    const PrintObject &plain  = slice_meshes_with_modifiers(plain_print, plain_model, config, parts(), {});
    const PrintObject &object = slice_meshes_with_modifiers(print, model, config, parts(), { modifier });
    REQUIRE(object.layers().size() == 30);
    const ShellProbe plain_probe(plain);
    const ShellProbe probe(object);
    REQUIRE(probe.bottom_depth(30.) == 7);
    CHECK_FALSE(plain_probe.solid(10, plain_probe.at(9.8, 10.)));
    CHECK_FALSE(probe.solid(10, probe.at(9.8, 10.)));
}

// One modifier over x = 25..35 reinforcing walls and shells: 4 walls over the strap's 2, and the 7 layer top shell on the
// Taper of top_taper_modifier(). The walls taper over 2 * 5 bead widths, about 4 mm, tapered with Arachne, and step
// at the modifier on Default or with Classic, which keeps the step. The shell tapers the same either way: the layer k
// layers below the top is in the shell out to 7 - k mm from the modifier, to within the 0.5 mm grid of the field.
TEST_CASE("A modifier reinforcing walls and shells tapers each by its own transition", "[Shells][ShellTaper]")
{
    struct Variant { const char *wall_generator; const char *wall_transition; };
    const Variant variant = GENERATE(Variant{ "arachne", "taper" }, Variant{ "arachne", "default" }, Variant{ "classic", "taper" }, Variant{ "classic", "default" });
    CAPTURE(variant.wall_generator, variant.wall_transition);
    const bool walls_taper = std::string(variant.wall_generator) == "arachne" && std::string(variant.wall_transition) == "taper";

    ModifierBox modifier = top_taper_modifier();
    modifier.config.set_deserialize_strict({ { "wall_loops", 4 }, { "wall_thickness_transition", variant.wall_transition }, { "wall_transition_taper_ratio", 5. } });
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config("ensure_all", variant.wall_generator),
                                                            { make_cube(60., 20., 4.) }, { modifier });
    REQUIRE(object.layers().size() == 20);

    // The walls, half way up.
    const Layer &layer = *object.get_layer(10);
    CHECK(walls_across_side(layer, 30.) == 4);
    CHECK(walls_across_side(layer, 45.) == 2);
    // From beyond the walls a step lays along the modifier's outline at x = 35.
    bool three_walls = false;
    for (double x = 36.5; x < 40.; x += 0.1)
        three_walls = three_walls || walls_across_side(layer, x) == 3;
    CHECK(three_walls == walls_taper);

    // The shell.
    const ShellProbe probe(object);
    CHECK(probe.top_depth(30.) == 7);
    CHECK(probe.top_depth(45.) == 3);
    CHECK(probe.top_depth(15.) == 3);
    const double grid = 0.5;
    for (size_t k = 3; k <= 5; ++ k) {
        CAPTURE(k);
        const size_t layer_id = object.layers().size() - 1 - k;
        CHECK_THAT(probe.solid_edge(layer_id, 35., 45.), Catch::Matchers::WithinAbs(7. - double(k), grid));
        CHECK_THAT(probe.solid_edge(layer_id, 25., 15.), Catch::Matchers::WithinAbs(7. - double(k), grid));
    }
}

// A 60 x 20 x 4 mm plate with a bore over x = 26..34, y = 6..14, and a modifier over x = 20..40 reinforcing it: 4 walls over
// the plate's 2, tapered, and the 7 layer top and bottom shells of top_taper_modifier() over the plate's 3, tapered with a
// taper ratio of 5. The bore's walls and its rims on the top and bottom faces lie in the zone, so they get the modifier's
// walls and shells, and both return to the plate's outside the modifier: the layer k layers from the top or bottom is in
// the shell out to 7 - k mm from the modifier.
TEST_CASE("A modifier around a bore tapers both the walls and the shells of the plate", "[Shells][ShellTaper]")
{
    ModifierBox modifier = top_taper_modifier({ { "top_shell_layers", 7 }, { "bottom_shell_layers", 7 }, { "bottom_shell_transition", "taper" },
                                                { "bottom_shell_transition_taper_ratio", 5. }, { "wall_loops", 4 },
                                                { "wall_thickness_transition", "taper" }, { "wall_transition_taper_ratio", 5. } });
    modifier.x0 = 20.;
    modifier.x1 = 40.;
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config("ensure_all"),
                                                            { plate_with_bore(60.f, 20.f, 4.f, 26.f, 34.f, 6.f, 14.f) }, { modifier });
    REQUIRE(object.layers().size() == 20);

    // The walls, half way up: the modifier's around the bore, and the plate's well beyond the taper.
    const Layer &layer = *object.get_layer(10);
    CHECK(walls_across_line(layer, 23., 26.5) == 4);
    CHECK(walls_across_line(layer, 33.5, 37.) == 4);
    CHECK(walls_across_side(layer, 30.) == 4);
    CHECK(walls_across_side(layer, 55.) == 2);

    // The shells: the modifier's between its edge and the bore, the plate's beyond the taper, and in between a layer at a time.
    const ShellProbe probe(object);
    CHECK(probe.top_depth(22.) == 7);
    CHECK(probe.bottom_depth(22.) == 7);
    CHECK(probe.top_depth(55.) == 3);
    CHECK(probe.bottom_depth(5.) == 3);
    const double grid = 0.5;
    for (size_t k = 3; k <= 5; ++ k) {
        CAPTURE(k);
        const double expected = 7. - double(k);
        CHECK_THAT(probe.solid_edge(object.layers().size() - 1 - k, 40., 50.), Catch::Matchers::WithinAbs(expected, grid));
        CHECK_THAT(probe.solid_edge(k, 20., 10.), Catch::Matchers::WithinAbs(expected, grid));
    }
}

// With Only one wall on top surfaces, a modifier over x = 25..35 thinning the top shell to none, tapered back to the strap's
// 3 layers over 3 mm as in the test above. Inside the modifier the top layer is sparse infill, as stock makes it. Over the
// taper the strap keeps its top layer as a top surface, and so its single wall there.
TEST_CASE("A modifier thinning the top shell to none keeps the top surface and its single wall over the taper", "[Shells][ShellTaper]")
{
    DynamicPrintConfig config = projection_config("ensure_all");
    config.set_deserialize_strict({ { "only_one_wall_top", true } });
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, config, { make_cube(60., 20., 4.) },
                                                            { top_taper_modifier({ { "top_shell_layers", 0 } }) });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    const size_t top = object.layers().size() - 1;
    auto top_surface = [&probe, top](double x) {
        return probe.filled(top, probe.at(x, 10.), [](const Surface &surface) { return surface.surface_type == stTop; });
    };
    CHECK_FALSE(probe.solid(top, probe.at(30., 10.)));
    CHECK(top_surface(36.));
    CHECK(top_surface(45.));
    CHECK(top_surface(24.));
    const Layer &top_layer = *object.get_layer(int(top));
    CHECK(walls_across_side(top_layer, 37.) == 1);
    CHECK(walls_across_side(top_layer, 45.) == 1);
    CHECK(walls_across_side(*object.get_layer(int(top) - 4), 45.) == 2);
}

// The staircase of a thickening top taper lies over sparse infill at each step. bridge_over_infill() turns a step wider
// than the support it finds below into an internal bridge, and widens that bridge to anchor it, at most to the step
// above: going down, the shell only steps inward. It leaves no hole in any layer, also where the extra bridge layer
// turns the solid over a bridge into a second one, and no bridge narrower than a line. The taper of top_taper_modifier()
// at a taper ratio of rho runs (1.4 - 0.6) * rho mm, so the layer k layers below the top, below the 0.4 mm minimum the
// strap and the modifier share, is in the shell out to (7 - k) * 0.2 * rho mm from the modifier: 1 mm per layer at 5,
// 2 mm at 10, wider than the four solid spacings by which a step finds support on the one below. At 6 over 10% sparse
// infill the extra bridge layer leaves solid strips narrower than a line between the second bridge and the step's edge.
TEST_CASE("The staircase of a tapered top shell steps inward going down without holes or bridges narrower than a line", "[Shells][ShellTaper]")
{
    const char *ensure_vertical_shell_thickness = GENERATE("ensure_all", "none");
    const auto [taper_ratio, sparse_infill_density] = GENERATE(table<double, const char *>({ { 5., "15%" }, { 10., "15%" }, { 6., "10%" } }));
    const char *extra_bridge_layer              = GENERATE("disabled", "apply_to_all");
    CAPTURE(ensure_vertical_shell_thickness, taper_ratio, sparse_infill_density, extra_bridge_layer);

    DynamicPrintConfig config = projection_config(ensure_vertical_shell_thickness);
    config.set_deserialize_strict({ { "enable_extra_bridge_layer", extra_bridge_layer }, { "sparse_infill_density", sparse_infill_density } });
    ModifierBox modifier = top_taper_modifier();
    modifier.config.set_deserialize_strict({ { "top_shell_transition_taper_ratio", taper_ratio } });
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, config, { make_cube(60., 20., 4.) }, { modifier });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    const size_t     top = object.layers().size() - 1;
    // The second bridge layer replaces solid infill, it does not add to the shell.
    CHECK(probe.top_depth(30.) == 7);
    CHECK(probe.top_depth(48.) == 3);
    CHECK(probe.top_depth(12.) == 3);

    const double grid = 0.5;
    for (const double near : { 35., 25. }) {
        const double far  = near == 35. ? 48. : 12.;
        double       above = std::abs(far - near);
        for (size_t k = 1; k <= 6; ++ k) {
            CAPTURE(near, k);
            const double edge  = probe.solid_edge(top - k, near, far);
            const double level = k < 2 ? std::abs(far - near) : (7. - double(k)) * 0.2 * taper_ratio;
            CHECK(edge > level - grid);
            // The anchor of a bridge may overlap the step above by a fraction of a line.
            CHECK(edge < above + 0.25);
            above = edge;
        }
    }
    for (size_t k = 0; k <= 8; ++ k) {
        CAPTURE(k);
        std::string holes;
        for (double x = 12.; x <= 48.; x += 0.05)
            if (! probe.inside(top - k, probe.at(x, 10.)))
                holes += std::to_string(x) + "; ";
        CHECK(holes.empty());
        for (const LayerRegion *layerm : object.get_layer(int(top - k))->regions())
            for (const Surface &surface : layerm->fill_surfaces.surfaces)
                if (surface.surface_type == stInternalBridge)
                    CHECK_FALSE(shrink_ex({ surface.expolygon }, float(0.5 * layerm->flow(frSolidInfill).scaled_spacing())).empty());
    }
}

// Infill combination prints the sparse infill of two layers as one where both have it, so a combined layer never takes
// sparse infill from a layer the staircase of a tapered top shell made solid, and the shell is the same as without it.
TEST_CASE("Infill combination keeps the staircase of a tapered top shell", "[Shells][ShellTaper]")
{
    const char *ensure_vertical_shell_thickness = GENERATE("ensure_all", "none");
    CAPTURE(ensure_vertical_shell_thickness);

    auto slice = [ensure_vertical_shell_thickness](Print &print, Model &model, bool combine) -> const PrintObject & {
        DynamicPrintConfig config = projection_config(ensure_vertical_shell_thickness);
        // Two 0.2 mm layers combined into one of 0.4 mm.
        config.set_deserialize_strict({ { "infill_combination", combine }, { "infill_combination_max_layer_height", "0.4" } });
        return slice_meshes_with_modifiers(print, model, config, { make_cube(60., 20., 4.) }, { top_taper_modifier() });
    };
    Print plain_print, print;
    Model plain_model, model;
    const PrintObject &plain  = slice(plain_print, plain_model, false);
    const PrintObject &object = slice(print, model, true);
    REQUIRE(object.layers().size() == 20);
    auto solid = [](const Layer &layer) {
        Polygons out;
        for (const LayerRegion *layerm : layer.regions())
            for (const Surface &surface : layerm->fill_surfaces.surfaces)
                if (surface.is_solid())
                    append(out, to_polygons(surface.expolygon));
        return union_(out);
    };
    const double tiny_area = scaled<double>(0.1) * scaled<double>(0.1);
    bool         combined  = false;
    for (size_t i = 0; i < object.layers().size(); ++ i) {
        CAPTURE(i);
        const Polygons layer_solid = solid(*object.get_layer(int(i)));
        const Polygons plain_solid = solid(*plain.get_layer(int(i)));
        CHECK(area(diff(layer_solid, plain_solid)) < tiny_area);
        CHECK(area(diff(plain_solid, layer_solid)) < tiny_area);
        for (const LayerRegion *layerm : object.get_layer(int(i))->regions())
            for (const Surface &surface : layerm->fill_surfaces.surfaces)
                if (surface.surface_type == stInternal && surface.thickness_layers > 1) {
                    combined = true;
                    for (size_t j = i + 1 - surface.thickness_layers; j <= i; ++ j)
                        CHECK(area(intersection(to_polygons(surface.expolygon), solid(*object.get_layer(int(j))))) < tiny_area);
                }
    }
    CHECK(combined);
    const ShellProbe probe(object);
    CHECK(probe.top_depth(30.) == 7);
    CHECK(probe.top_depth(45.) == 3);
}

// Default is a transition that steps, Match walls steps with walls that step, the shell transitions only act set on a modifier,
// and a modifier with tapered shells that keeps the part's shell has nothing to taper, so none of these changes a single command
// of the G-code.
TEST_CASE("Without a modifier tapering a shell the G-code is that of a slice without the shell transitions", "[Shells][ShellTaper]")
{
    const char       *wall_generator = GENERATE("classic", "arachne");
    const std::string case_name      = GENERATE("modifiers on Default", "modifiers on Match walls with Default walls",
                                                "transitions set in the process and on the part", "tapered modifier keeping the shell");
    CAPTURE(wall_generator, case_name);

    const DynamicPrintConfig plain_config = shell_config(wall_generator);
    DynamicPrintConfig       keyed_config = plain_config;
    std::vector<ModifierBox> plain_modifiers, keyed_modifiers;
    // One modifier deepening the shells and one thinning them.
    auto both = [](std::initializer_list<ConfigBase::SetDeserializeItem> items) {
        return std::vector<ModifierBox>{ modifier_box(15., 25., shell_modifier_config(items)),
                                         modifier_box(-5., 5., [&items]() {
                                             DynamicPrintConfig config = shell_modifier_config({ { "top_shell_layers", 1 }, { "bottom_shell_layers", 1 } });
                                             config.set_deserialize_strict(items);
                                             return config;
                                         }()) };
    };
    if (case_name == "modifiers on Default") {
        plain_modifiers = both({});
        keyed_modifiers = both({ { "top_shell_transition", "default" }, { "top_shell_transition_taper_ratio", 5. },
                                 { "bottom_shell_transition", "default" }, { "bottom_shell_transition_taper_ratio", 5. } });
    } else if (case_name == "modifiers on Match walls with Default walls") {
        plain_modifiers = both({});
        keyed_modifiers = both({ { "top_shell_transition", "match_walls" }, { "bottom_shell_transition", "match_walls" },
                                 { "wall_thickness_transition", "default" } });
    } else if (case_name == "transitions set in the process and on the part") {
        keyed_config.set_deserialize_strict({ { "top_shell_transition", "taper" }, { "top_shell_transition_taper_ratio", 5. },
                                              { "bottom_shell_transition", "taper" }, { "bottom_shell_transition_taper_ratio", 5. } });
    } else {
        // A modifier region of its own, which by itself splits the part's fills, so that only the transitions differ.
        plain_modifiers = { modifier_box(15., 25., part_config({ { "sparse_infill_density", "40%" } })) };
        keyed_modifiers = { modifier_box(15., 25., part_config({ { "sparse_infill_density", "40%" }, { "top_shell_transition", "taper" },
                                                                 { "bottom_shell_transition", "taper" } })) };
    }

    Print plain_print, keyed_print;
    Model plain_model, keyed_model;
    slice_parts_with_modifiers(plain_print, plain_model, plain_config, one_part, plain_modifiers);
    slice_parts_with_modifiers(keyed_print, keyed_model, keyed_config, one_part, keyed_modifiers, [&case_name](ModelObject &object) {
        if (case_name == "transitions set in the process and on the part")
            object.volumes.front()->config.apply(part_config({ { "top_shell_transition", "taper" }, { "bottom_shell_transition", "taper" } }));
    });
    const std::vector<std::string> plain = gcode_commands(gcode(plain_print));
    const std::vector<std::string> keyed = gcode_commands(gcode(keyed_print));
    REQUIRE(plain.size() > 1000);
    const std::string difference = first_difference(plain, keyed);
    CAPTURE(difference);
    CHECK(difference.empty());
}

namespace {

// A 7 layer (1.4 mm) top shell over x = 25..35 of the strap, tapered back to its 3 layers (0.6 mm) with a taper ratio of 10:
// over (1.4 - 0.6) * 10 = 8 mm, so the layer k layers below the top is in the shell out to 2 * (7 - k) mm from the modifier.
ModifierBox long_top_taper_modifier(std::initializer_list<ConfigBase::SetDeserializeItem> items = {})
{
    ModifierBox modifier = top_taper_modifier();
    modifier.config.set_deserialize_strict({ { "top_shell_transition_taper_ratio", 10. } });
    modifier.config.set_deserialize_strict(items);
    return modifier;
}

// Adds a volume of the type over x = x0..x1, y = y0..y1 through the whole height of the strap.
void add_box(ModelObject &object, ModelVolumeType type, double x0, double x1, double y0, double y1, const DynamicPrintConfig &config = {})
{
    TriangleMesh mesh = make_cube(x1 - x0, y1 - y0, 6.);
    mesh.translate(float(x0), float(y0), -1.f);
    object.add_volume(std::move(mesh), type, false)->config.apply(config);
}

// How many layers from the top (bottom) face of the object its shell tapers put in the shell at (x, y), none where they do not
// decide. The printed shell can be a layer deeper, where bridge_over_infill() widens its deepest layer to anchor it.
std::optional<size_t> tapered_layers(const PrintObject &object, ShellSide side, double x, double y = 10.)
{
    const auto field = build_shell_depth_field(object);
    if (field == nullptr)
        return std::nullopt;
    const std::vector<LayerShellLevels> levels = make_shell_levels(*field, object);
    const ShellLevels &face = side == ShellSide::Top ? levels.back().top : levels.front().bottom;
    const Point        p    = ShellProbe(object).at(x, y);
    auto covers = [&p](const Polygons &polygons) {
        const ExPolygons pieces = union_ex(polygons);
        return std::any_of(pieces.begin(), pieces.end(), [&p](const ExPolygon &piece) { return piece.contains(p); });
    };
    if (! covers(face.reach))
        return std::nullopt;
    size_t layers = 0;
    while (layers < face.level.size() && covers(face.level[layers]))
        ++ layers;
    return layers;
}

// The warnings about volumes the shell taper is not measured around.
std::string shell_cut_warnings(const Print &print)
{
    const std::string warnings = step_warnings(print, posPrepareInfill);
    return warnings.find("does not take") == std::string::npos ? std::string() : warnings;
}

} // namespace

// The strap with the 8 mm taper of long_top_taper_modifier() and a volume over x = 35.5..36.5, y = 3..17 through it, on the taper.
// At (39.5, 10) the modifier is 4.5 mm away straight across the volume, where the shell would be 7 - 4.5 / 2 = 4.75, so 5
// layers deep. Around the volume, past its corner at (36.5, 17), it is 0.5 + 1 + sqrt(3^2 + 7^2) = 9.1 mm away, beyond the
// taper. A negative volume, or a modifier with a top shell of its own, takes from the strap's shell, so the shell there is
// the strap's 3 layers. A modifier with only walls of its own shares the shell, and the taper runs across it.
TEST_CASE("The top shell behind a volume cut from it on the taper follows the taper around the volume", "[Shells][ShellTaper]")
{
    struct Variant { const char *name; ModelVolumeType type; DynamicPrintConfig config; bool cut; };
    const ModelVolumeType NEGATIVE = ModelVolumeType::NEGATIVE_VOLUME, MODIFIER = ModelVolumeType::PARAMETER_MODIFIER;
    const std::vector<Variant> variants {
        { "negative volume", NEGATIVE, {}, true },
        { "modifier with a top shell of its own", MODIFIER, part_config({ { "top_shell_layers", 2 } }), true },
        { "modifier with walls and a top shell of its own", MODIFIER, part_config({ { "top_shell_layers", 2 }, { "wall_loops", 3 } }), true },
        { "modifier with walls of its own", MODIFIER, part_config({ { "wall_loops", 3 } }), false },
    };
    const size_t idx = GENERATE(0u, 1u, 2u, 3u);
    REQUIRE(variants.size() == 4);
    const Variant &variant = variants[idx];
    CAPTURE(variant.name);

    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config("ensure_all"), { make_cube(60., 20., 4.) },
                                                            { long_top_taper_modifier() }, {}, [&variant](ModelObject &object) {
                                                                add_box(object, variant.type, 35.5, 36.5, 3., 17., variant.config);
                                                            });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    CHECK(probe.top_depth(30.) == 7);
    CHECK(tapered_layers(object, ShellSide::Top, 39.5) == (variant.cut ? std::nullopt : std::optional<size_t>(5)));
    // Off the volume's shadow the taper runs straight: 5 mm out the shell is 7 - 5 / 2 = 4.5, so 5 layers deep.
    CHECK(tapered_layers(object, ShellSide::Top, 40., 1.5) == std::optional<size_t>(5));
    // As printed: the fifth layer is in the shell behind the volume only if the taper runs across it.
    CHECK(probe.solid(15, probe.at(39.5, 10.)) == ! variant.cut);
    CHECK(probe.top_depth(50.) == 3);
    CHECK(shell_cut_warnings(print).empty());
}

// A bore cut by a negative volume over x = 28..32, y = 6..14, inside the modifier. Around it the shell is the modifier's, and
// beyond the modifier the taper is that of the strap without the bore: 5 mm out, 7 - 5 / 2 = 4.5, so 5 layers deep.
TEST_CASE("The top shell around a negative volume in the zone of a tapered top shell is the zone's", "[Shells][ShellTaper]")
{
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config("ensure_all"), { make_cube(60., 20., 4.) },
                                                            { long_top_taper_modifier() }, {}, [](ModelObject &object) {
                                                                add_box(object, ModelVolumeType::NEGATIVE_VOLUME, 28., 32., 6., 14.);
                                                            });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    CHECK(probe.top_depth(30., 17.) == 7);
    CHECK(probe.top_depth(26.5) == 7);
    CHECK(probe.top_depth(33.5) == 7);
    CHECK(probe.top_depth(40.) == 5);
    CHECK(probe.top_depth(20.) == 5);
    CHECK(shell_cut_warnings(print).empty());
}

// A hole over x = 35.5..36.5, y = 3..17 on the taper, with the modifier also tapering 4 walls back to the strap's 2 with a taper
// ratio of 10, over about 8 mm. Half way up, the hole's side facing the modifier is 0.5 mm along the top face and 2 mm down from
// it, less than half way down the taper, so it has 3 walls. The shell behind the hole follows the shell taper around it.
TEST_CASE("A negative volume on the taper of both a tapered wall and a tapered top shell is walled and shelled by each taper", "[Shells][ShellTaper]")
{
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config("ensure_all"), { make_cube(60., 20., 4.) },
                                                            { long_top_taper_modifier({ { "wall_loops", 4 }, { "wall_thickness_transition", "taper" },
                                                                                        { "wall_transition_taper_ratio", 10. } }) },
                                                            {}, [](ModelObject &object) {
                                                                add_box(object, ModelVolumeType::NEGATIVE_VOLUME, 35.5, 36.5, 3., 17.);
                                                            });
    REQUIRE(object.layers().size() == 20);
    CHECK(walls_across_line(*object.get_layer(10), 33., 35.45) == 3);
    CHECK(ShellProbe(object).top_depth(30.) == 7);
    CHECK_FALSE(tapered_layers(object, ShellSide::Top, 39.5).has_value());
    CHECK(tapered_layers(object, ShellSide::Top, 40., 1.5) == std::optional<size_t>(5));
    CHECK(shell_cut_warnings(print).empty());
    CHECK(step_warnings(print, posPerimeters).empty());
}

// The modifier tapers both shells to 7 layers over 8 mm, and a modifier over x = 35.5..36.5, y = 3..17 has a top shell of its
// own but the strap's bottom shell. The top shell behind it is measured around it, and the bottom shell straight across it.
TEST_CASE("A volume taking from only the top shell leaves the bottom shell's taper across it", "[Shells][ShellTaper]")
{
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config("ensure_all"), { make_cube(60., 20., 4.) },
                                                            { long_top_taper_modifier({ { "bottom_shell_layers", 7 }, { "bottom_shell_transition", "taper" },
                                                                                        { "bottom_shell_transition_taper_ratio", 10. } }) },
                                                            {}, [](ModelObject &object) {
                                                                add_box(object, ModelVolumeType::PARAMETER_MODIFIER, 35.5, 36.5, 3., 17.,
                                                                        part_config({ { "top_shell_layers", 2 } }));
                                                            });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    CHECK(probe.top_depth(30.) == 7);
    CHECK(probe.bottom_depth(30.) == 7);
    CHECK_FALSE(tapered_layers(object, ShellSide::Top, 39.5).has_value());
    // The bottom shell's 0.2 mm minimum is under its 3 layers' 0.6 mm, so it tapers over the same 8 mm as the top's.
    CHECK(tapered_layers(object, ShellSide::Bottom, 39.5) == std::optional<size_t>(5));
    CHECK(shell_cut_warnings(print).empty());
}

// Two triangles, which no repair makes a solid of: slicing cuts nothing with them, and the solid cannot be built. The taper is
// measured on the strap, straight across them, with a warning.
TEST_CASE("A volume that bounds no solid within reach of a tapered shell is reported and leaves the taper on the part", "[Shells][ShellTaper]")
{
    indexed_triangle_set sheets;
    sheets.vertices = { Vec3f(35.5f, 3.f, -1.f), Vec3f(36.5f, 3.f, -1.f), Vec3f(35.5f, 17.f, -1.f),
                        Vec3f(35.5f, 3.f, 5.f), Vec3f(36.5f, 3.f, 5.f), Vec3f(35.5f, 17.f, 5.f) };
    sheets.indices  = { stl_triangle_vertex_indices(0, 1, 2), stl_triangle_vertex_indices(3, 4, 5) };
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config("ensure_all"), { make_cube(60., 20., 4.) },
                                                            { long_top_taper_modifier() }, {}, [&sheets](ModelObject &object) {
                                                                object.volumes.back()->name = "taper";
                                                                object.name                 = "strap";
                                                                object.add_volume(TriangleMesh(sheets), ModelVolumeType::NEGATIVE_VOLUME, false);
                                                            });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    CHECK(probe.top_depth(30.) == 7);
    CHECK(tapered_layers(object, ShellSide::Top, 39.5) == std::optional<size_t>(5));
    CHECK_THAT(shell_cut_warnings(print), Catch::Matchers::ContainsSubstring("modifier taper of object strap"));
    CHECK_THAT(shell_cut_warnings(print), Catch::Matchers::ContainsSubstring("does not take the negative volumes"));
}

// A pocket cut by a negative volume into the top of a 6 mm high strap, over x = 28..32, y = 6..14 from z = 3 up, all inside the
// modifier. Its floor is a top surface in the zone, 3 mm off every face of the strap, and has the modifier's 7 layers under it.
TEST_CASE("The floor of a pocket cut by a negative volume in the zone of a tapered top shell has the zone's shell", "[Shells][ShellTaper]")
{
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config("ensure_all"), { make_cube(60., 20., 6.) },
                                                            { long_top_taper_modifier() }, {}, [](ModelObject &object) {
                                                                TriangleMesh pocket = make_cube(4., 8., 4.);
                                                                pocket.translate(28.f, 6.f, 3.f);
                                                                object.add_volume(std::move(pocket), ModelVolumeType::NEGATIVE_VOLUME, false);
                                                            });
    REQUIRE(object.layers().size() == 30);
    const ShellProbe probe(object);
    CHECK_FALSE(probe.inside(20, probe.at(30., 10.)));
    CHECK(probe.top_depth(30.) == 7);
    CHECK(shell_cut_warnings(print).empty());
}

// The outer modifier over x = 20..40 tapers 5 layers back to the strap's 3 with a taper ratio of 10, over 4 mm, and the one
// nested in it 7 layers back to the outer one's 5. The nested one is no cut, so the tapers are those without one, and nothing is
// reported. A hole on the outer taper, over x = 40.5..41.5, y = 3..17, is gone around: behind it the shell is the strap's, where
// straight across, 2.8 mm out, it would be 5 - 2.8 / 2 = 3.6, so 4 layers deep.
TEST_CASE("A modifier with a tapered top shell nested in another one is not cut from the outer one's taper", "[Shells][ShellTaper]")
{
    const bool hole = GENERATE(false, true);
    CAPTURE(hole);
    ModifierBox outer = long_top_taper_modifier({ { "top_shell_layers", 5 } });
    outer.x0          = 20.;
    outer.x1          = 40.;
    Print print;
    Model model;
    const PrintObject &object = slice_meshes_with_modifiers(print, model, projection_config("ensure_all"), { make_cube(60., 20., 4.) },
                                                            { outer, long_top_taper_modifier() }, {}, [hole](ModelObject &object) {
                                                                if (hole)
                                                                    add_box(object, ModelVolumeType::NEGATIVE_VOLUME, 40.5, 41.5, 3., 17.);
                                                            });
    REQUIRE(object.layers().size() == 20);
    const ShellProbe probe(object);
    CHECK(probe.top_depth(30.) == 7);
    CHECK(tapered_layers(object, ShellSide::Top, 42.8) == (hole ? std::nullopt : std::optional<size_t>(4)));
    CHECK(probe.top_depth(50.) == 3);
    CHECK(shell_cut_warnings(print).empty());
}
