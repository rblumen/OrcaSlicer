#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "libslic3r/Config.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintBase.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"

#include <algorithm>
#include <cstddef>
#include <initializer_list>
#include <string>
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
