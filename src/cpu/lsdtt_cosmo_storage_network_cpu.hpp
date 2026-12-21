// lsdtt_cosmo_storage_network_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Network engine of the cosmogenic sand-storage tracer.
//
// SOURCES are the rasters lsdtt-cosmo-prediction writes: per-pixel Be-10,
// Al-26 and C-14 concentrations and the accumulation weight (the effective
// erosion rate, or the quartz weight when quartz fertility or ice is on). A
// pixel takes part only where all four are valid, exactly as in
// calculate_accumulated_crn_raster_multi.
//
// ROUTING. Hillslope pixels never change, so their fluxes are summed once into
// the channel pixel each drains to (its "lateral" input). Each model year then
// walks the channel pixels in topological order (upstream first): the flux
// leaving a channel pixel is its lateral input plus what its channel donors
// pass on, after the storage model has exchanged material with it. Storage
// models act at the downstream-most pixel of each link (a link is the channel
// between two junctions, identified by its upstream junction).
//
// INSTANTANEOUS RUN. With no storage model the flux is the forward-push
// accumulation of calculate_accumulated_crn_raster_multi, done with the same
// products (double(conc) * double(weight)) in the same order. The
// accumulated concentration is atoms / weight.
//
// A Flux carries, per year:
//   bulk     g of sediment (from the erosion rate and the cell area)
//   weight   the accumulation weight, summed as the kernel sums it
//   atoms[n] weight * concentration, summed (so atoms / weight = concentration)
// The quartz share of the bulk, needed to turn a deposit's bulk thickness into
// carried atoms, is weight_to_grams * weight / bulk.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_NETWORK_CPU_HPP
#define LSDTT_COSMO_STORAGE_NETWORK_CPU_HPP

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

#include "lsdtt_cosmo_raster_cpu.hpp"
#include "lsdtt_cosmo_storage_stratigraphy_cpu.hpp"

namespace lsdtt
{

class lsdtt_flowinfo;
class lsdtt_junction_network_cpu;

namespace cosmo_storage
{

struct Flux
{
    double bulk = 0.0;
    double weight = 0.0;
    std::array<double, kNuclides> atoms{{0.0, 0.0, 0.0}};
    double stored = 0.0;   // g of the bulk that has been through storage

    Flux& operator+=(const Flux& o)
    {
        bulk += o.bulk; weight += o.weight; stored += o.stored;
        for (int n = 0; n < kNuclides; ++n) atoms[n] += o.atoms[n];
        return *this;
    }
    // Add (now - before) to every component: replaces a part `before` of this
    // flux by `now`. Adds exact zeros when now == before.
    void replace_part(const Flux& before, const Flux& now)
    {
        bulk += now.bulk - before.bulk; weight += now.weight - before.weight;
        stored += now.stored - before.stored;
        for (int n = 0; n < kNuclides; ++n) atoms[n] += now.atoms[n] - before.atoms[n];
    }
    // Keep a fraction s of every component (0 <= s <= 1).
    void scale(double s)
    {
        bulk *= s; weight *= s; stored *= s;
        for (int n = 0; n < kNuclides; ++n) atoms[n] *= s;
    }
    double concentration(int n) const { return atoms[n] / weight; }
};

enum class WeightKind
{
    erosion_eff,        // weight raster = effective erosion rate, g cm^-2 yr^-1
    quartz_kg_m2_yr     // weight raster = quartz delivered, kg m^-2 yr^-1
};

struct NetworkSources
{
    std::vector<Flux> pixel;        // per pixel (row-major); zero where invalid
    std::vector<std::uint8_t> valid;
    double weight_to_grams = 0.0;   // grams per unit of weight, per pixel per year
    double cell_area_m2 = 0.0;
};

// Builds per-pixel source fluxes. bulk_eff_erate is the effective erosion rate
// raster (g cm^-2 yr^-1) used for the bulk sediment mass; it may be the same
// raster as `weight` (kind erosion_eff).
//
// window_fraction (optional): per pixel, the fraction of that source's quartz
// supply that falls in the sample's sieve window. The mixing weight is then
// weight x window_fraction, so a sample is the mean over quartz IN THE WINDOW
// (bulk mass is unchanged). A pixel where it is nodata is not a source. With
// no raster, or a fraction of exactly 1, the sources are unchanged bit for bit.
NetworkSources build_network_sources(const MultiNuclideRasters& conc,
                                     const lsdtt_raster_cpu& weight,
                                     WeightKind kind,
                                     const lsdtt_raster_cpu& bulk_eff_erate,
                                     const lsdtt_raster_cpu* window_fraction = nullptr);

// A storage model exchanges material with the flux at channel pixels (if
// acts_on_pixels()) and with the flux leaving each link.
//
// STEPPING. If no model in the chain acts on pixels, the network steps LINKS,
// not pixels: between junctions nothing but the (constant) lateral inputs
// joins the flux, so a link's outflow is its inflow plus the sum of its
// lateral inputs, and its interior pixels are rebuilt when reported as the
// inflow plus the running sum of lateral inputs. enter_link() is then called
// once per link with the two parts separately, before they are combined and
// exchange() acts. With a per-pixel model in the chain every channel pixel is
// stepped and enter_link() is not called.
//
// HEADS. If acts_on_heads(), exchange_head() is called once a year for every
// first-order link (no link feeds it) with the lateral input of its head
// pixel alone, before that input joins anything, under both steppings. Under
// link stepping the change is carried into the link's lateral input; the
// interior pixels of the link, rebuilt for reporting, still show the
// unchanged head input (exchanges act at the link outlet).
class StorageModel
{
public:
    virtual ~StorageModel() = default;
    virtual void begin_year(double /*t*/) {}
    // Link stepping only: inflow is the flux entering the link's head pixel
    // from upstream links, lateral the link's summed lateral inputs.
    virtual void enter_link(std::int32_t /*link*/, Flux& /*inflow*/, Flux& /*lateral*/, double /*t*/) {}
    virtual bool acts_on_heads() const { return false; }
    virtual void exchange_head(std::int32_t /*link*/, Flux& /*head_lateral*/, double /*t*/) {}
    // f is the flux leaving the channel pixel `flat` (of link `link`) this
    // year, before any link exchange. Called only if acts_on_pixels().
    virtual bool acts_on_pixels() const { return false; }
    // True if the model works only through enter_link(); the network refuses
    // to step pixels with it (it would never be called).
    virtual bool needs_link_stepping() const { return false; }
    virtual void exchange_pixel(std::int64_t /*flat*/, std::int32_t /*link*/, Flux& /*f*/,
                                double /*t*/) {}
    // f is the flux leaving the link's downstream-most pixel this year; the
    // model may take material out of it (deposition) or add to it (release).
    virtual void exchange(std::int32_t /*link*/, Flux& /*f*/, double /*t*/) {}
    virtual void end_year(double /*t*/) {}
};

// Several models acting together, in order (for example the active layer,
// then valley-floor storage).
class CompositeStorageModel : public StorageModel
{
public:
    explicit CompositeStorageModel(std::vector<StorageModel*> models) : models_(std::move(models)) {}
    void begin_year(double t) override { for (auto* m : models_) m->begin_year(t); }
    void enter_link(std::int32_t link, Flux& inflow, Flux& lateral, double t) override
    {
        for (auto* m : models_) m->enter_link(link, inflow, lateral, t);
    }
    bool acts_on_pixels() const override
    {
        for (auto* m : models_) if (m->acts_on_pixels()) return true;
        return false;
    }
    bool acts_on_heads() const override
    {
        for (auto* m : models_) if (m->acts_on_heads()) return true;
        return false;
    }
    void exchange_head(std::int32_t link, Flux& head_lateral, double t) override
    {
        for (auto* m : models_) if (m->acts_on_heads()) m->exchange_head(link, head_lateral, t);
    }
    bool needs_link_stepping() const override
    {
        for (auto* m : models_) if (m->needs_link_stepping()) return true;
        return false;
    }
    void exchange_pixel(std::int64_t flat, std::int32_t link, Flux& f, double t) override
    {
        for (auto* m : models_) if (m->acts_on_pixels()) m->exchange_pixel(flat, link, f, t);
    }
    void exchange(std::int32_t link, Flux& f, double t) override
    {
        for (auto* m : models_) m->exchange(link, f, t);
    }
    void end_year(double t) override { for (auto* m : models_) m->end_year(t); }
private:
    std::vector<StorageModel*> models_;
};

// The channel network and the flux through it.
//
// MEMORY. The static description (channel pixels, links, lateral inputs, the
// instantaneous flux at every pixel) is built once and SHARED by copies, so
// the three runs of a scenario cost one description plus three sets of state.
// Copy a network before running it to get another run on the same network.
// State is held per channel pixel (pixel stepping) or per link (link
// stepping), never per grid cell.
class StorageNetwork
{
public:
    StorageNetwork(const lsdtt_flowinfo& flow,
                   const lsdtt_junction_network_cpu& junctions,
                   const NetworkSources& sources);

    // One model year. model may be null (instantaneous routing). A network
    // keeps the stepping (pixels or links) of its first year; a model whose
    // acts_on_pixels() differs later is refused.
    void run_year(double t, StorageModel* model);
    bool steps_links() const { return mode_ == Mode::links; }
    // Step pixels even with no per-pixel model (call before the first year).
    // Runs to be compared bit for bit must use the same stepping, since the
    // two add the same fluxes in a different order; run_three does this.
    void use_pixel_stepping();

    // Start / stop adding annual fluxes into the reported mean.
    void reset_report();
    int report_years() const { return report_years_; }

    // Flux leaving pixel `flat` in the last year (channel pixels; before the
    // first year, and at hillslope pixels, the instantaneous flux). Under link
    // stepping an interior pixel carries its link's inflow plus the lateral
    // inputs down to it; exchanges act at the link outlet.
    Flux last_flux(std::int64_t flat) const;

    // Mean concentration over the reported years at every pixel: atoms / weight
    // of the summed fluxes. NaN where the pixel carries no weight.
    std::vector<double> reported_concentration(int nuclide) const;
    std::vector<double> reported_bulk_per_year() const;
    // Share of the reported bulk flux that has been through storage.
    std::vector<double> reported_stored_fraction() const;

    // Network description.
    const std::vector<std::int64_t>& channel_order() const { return d_->channel_order; }
    std::int64_t n_channel_pixels() const { return static_cast<std::int64_t>(d_->channel_order.size()); }
    // Index of a channel pixel in channel_order(), -1 off the channel.
    std::int32_t channel_index(std::int64_t flat) const { return d_->chan_index[flat]; }
    std::int32_t link_of(std::int64_t flat) const
    {
        const std::int32_t c = d_->chan_index[flat];
        return c < 0 ? -1 : d_->chan_link[c];
    }
    bool is_link_outlet(std::int64_t flat) const
    {
        const std::int32_t c = d_->chan_index[flat];
        return c >= 0 && d_->chan_is_outlet[c] != 0;
    }
    // Channel receiver of a channel pixel, -1 at a network outlet and off the channel.
    std::int64_t receiver(std::int64_t flat) const
    {
        const std::int32_t c = d_->chan_index[flat];
        return c < 0 ? -1 : d_->chan_receiver[c];
    }
    const std::vector<std::int32_t>& links() const { return d_->links; }
    // Links upstream first (every link after all links that feed it).
    const std::vector<std::int32_t>& links_in_order() const { return d_->link_order; }
    // Channel pixels of a link, upstream first.
    const std::vector<std::int64_t>& link_pixels(std::int32_t link) const;
    // Link fed by a link's outflow, -1 at a network outlet.
    std::int32_t link_receiver(std::int32_t link) const { return d_->link_receiver[link]; }
    // True if no link feeds this link (its head is a channel head).
    bool is_first_order(std::int32_t link) const { return d_->link_first_order[link] != 0; }
    // Long-term mean flux entering the network at a channel pixel from its
    // hillslopes and itself (no channel inflow); zero off the channel.
    const Flux& lateral(std::int64_t flat) const;
    // The link whose channel pixel this pixel's flow reaches first (its own
    // link on the channel); -1 if it reaches no channel. A pixel's source
    // flux is in that link's lateral input.
    std::int32_t drainage_link(std::int64_t flat) const { return d_->drainage_link[flat]; }
    // Sum of lateral(k) over a link's pixels.
    const Flux& link_lateral(std::int32_t link) const { return d_->link_lateral[link]; }

    // Instantaneous accumulated flux at every pixel (the no-storage answer).
    const std::vector<Flux>& instantaneous() const { return d_->instantaneous; }

    std::int64_t n_pixels() const { return static_cast<std::int64_t>(d_->instantaneous.size()); }

private:
    struct Description
    {
        std::vector<std::int64_t> channel_order;   // flat, topological
        std::vector<std::int32_t> chan_index;      // per grid cell, -1 off channel
        std::vector<std::int64_t> chan_receiver;   // per channel pixel, flat, -1 if none
        std::vector<std::int32_t> chan_link;
        std::vector<std::uint8_t> chan_is_outlet;
        std::vector<Flux> chan_lateral;
        std::vector<Flux> chan_prefix_lateral;     // lateral summed from the link head, inclusive
        std::vector<std::int32_t> links, link_order, link_receiver;
        std::vector<std::uint8_t> link_first_order;          // by link id
        std::vector<std::vector<std::int64_t>> link_pixels;   // indexed by link id
        std::vector<Flux> link_lateral;
        std::vector<Flux> instantaneous;           // per grid cell
        std::vector<std::int32_t> drainage_link;   // per grid cell, -1 if it reaches no channel
    };
    enum class Mode { unset, pixels, links };

    // Sum over the reported years at channel index c.
    Flux reported_sum(std::int32_t c) const;
    void start(Mode m);

    std::shared_ptr<const Description> d_;
    Mode mode_ = Mode::unset;
    // Pixel stepping, per channel index.
    std::vector<Flux> last_, work_, sum_;
    // Link stepping, per link id.
    std::vector<Flux> in_, out_, sum_in_, sum_out_;
    int report_years_ = 0;
};

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif  // LSDTT_COSMO_STORAGE_NETWORK_CPU_HPP
