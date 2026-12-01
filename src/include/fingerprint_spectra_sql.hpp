#pragma once

namespace duckdb {

static constexpr const char DUCKSMILES_FEATURE_SQL[] = R"ducksql(
-- Decode a fingerprint into zero-based ON-bit indices, least-significant bit first within each byte.
CREATE MACRO main.chem_fp_on_bits(fp) AS
list_filter(range(8 * octet_length(fp::BLOB)), lambda i:
    get_bit(fp::BLOB::BIT, (8 * (i // 8) + 7 - i % 8)::INTEGER) = 1);

-- Pack bit indices into DuckSMILES byte order. Duplicate indices are harmless and the last byte is zero-padded.
CREATE MACRO main.chem_fp_from_bits(indices, n_bits) AS
CASE WHEN n_bits = 0 AND len(indices) = 0 THEN ''::BLOB
     WHEN n_bits BETWEEN 1 AND 1048576 AND n_bits = trunc(n_bits)
          AND indices IS NOT NULL AND len(list_filter(indices, lambda bit_idx:
              bit_idx IS NULL OR bit_idx <> trunc(bit_idx) OR bit_idx < 0 OR bit_idx >= n_bits)) = 0 THEN (
    WITH flags AS (
        SELECT bit_idx::BIGINT // 8 AS byte_idx, bit_or(1::BIGINT << (bit_idx::BIGINT % 8)) AS byte_value
        FROM unnest(indices) bits(bit_idx) GROUP BY 1
    )
    SELECT unhex(string_agg(lpad(hex(coalesce(byte_value, 0)), 2, '0'), '' ORDER BY byte_idx))
    FROM range((n_bits::BIGINT + 7) // 8) bytes(byte_idx) LEFT JOIN flags USING (byte_idx)
) END;

-- Count shared ON, A-only, B-only and shared OFF bits for equal-length fingerprints.
CREATE MACRO main.chem_fp_contingency(fp_a, fp_b) AS
CASE WHEN fp_a::BLOB = ''::BLOB AND fp_b::BLOB = ''::BLOB THEN
    struct_pack(both_on := 0, only_a := 0, only_b := 0, both_off := 0)
WHEN octet_length(fp_a::BLOB) = octet_length(fp_b::BLOB) THEN struct_pack(
    both_on := bit_count(fp_a::BLOB::BIT & fp_b::BLOB::BIT),
    only_a := bit_count(fp_a::BLOB::BIT & ~fp_b::BLOB::BIT),
    only_b := bit_count(fp_b::BLOB::BIT & ~fp_a::BLOB::BIT),
    both_off := bit_count(~(fp_a::BLOB::BIT | fp_b::BLOB::BIT))) END;

-- Return the number of bit positions that differ between two fingerprints.
CREATE MACRO main.chem_fp_hamming(fp_a, fp_b) AS
CASE WHEN fp_a::BLOB = ''::BLOB AND fp_b::BLOB = ''::BLOB THEN 0
     WHEN octet_length(fp_a::BLOB) = octet_length(fp_b::BLOB) THEN bit_count(xor(fp_a::BLOB::BIT, fp_b::BLOB::BIT)) END;

-- Screen a candidate for every bit in a query fingerprint. This is a bit-containment test.
CREATE MACRO main.chem_fp_contains(candidate, required) AS
CASE WHEN candidate::BLOB = ''::BLOB AND required::BLOB = ''::BLOB THEN true
     WHEN octet_length(candidate::BLOB) = octet_length(required::BLOB)
     THEN (candidate::BLOB::BIT & required::BLOB::BIT) = required::BLOB::BIT END;

-- Build a consensus fingerprint from bits present in at least the requested fraction of equal-width inputs.
CREATE MACRO main.chem_fp_consensus(fingerprints, fraction) AS
CASE WHEN len(fingerprints) > 0 AND list_count(fingerprints) = len(fingerprints) AND fraction > 0 AND fraction <= 1
          AND len(list_distinct(list_transform(fingerprints, lambda f: octet_length(f::BLOB)))) = 1 THEN (
    WITH positions AS (
        SELECT unnest(chem_fp_on_bits(f)) AS idx FROM unnest(fingerprints) all_fp(f)
    ), kept AS (SELECT idx FROM positions GROUP BY idx HAVING count(*)::DOUBLE / len(fingerprints) >= fraction)
    SELECT CASE WHEN octet_length(fingerprints[1]::BLOB) = 0 THEN ''::BLOB
                ELSE chem_fp_from_bits(coalesce(list(idx), []::BIGINT[]), 8 * octet_length(fingerprints[1]::BLOB)) END
    FROM kept) END;

-- Compute the largest possible Tanimoto score from two ON-bit counts for exact prefiltering. Two empty inputs give zero, matching the native scorer.
CREATE MACRO main.chem_fp_tanimoto_bound(count_a, count_b) AS
CASE WHEN count_a >= 0 AND count_b >= 0 AND count_a = trunc(count_a) AND count_b = trunc(count_b)
          AND isfinite(count_a::DOUBLE) AND isfinite(count_b::DOUBLE)
     THEN coalesce(least(count_a, count_b)::DOUBLE / nullif(greatest(count_a, count_b), 0), 0.0) END;

-- Build an inclusive m/z interval using the larger of the ppm tolerance and an absolute tolerance in daltons.
CREATE MACRO main.chem_mz_window(target_mz, ppm, floor_da) AS
CASE WHEN target_mz > 0 AND isfinite(target_mz::DOUBLE) AND ppm >= 0 AND isfinite(ppm::DOUBLE) AND floor_da >= 0 AND isfinite(floor_da::DOUBLE)
     THEN struct_pack(lower_mz := target_mz - greatest(floor_da::DOUBLE, target_mz * (ppm / 1e6)),
                      upper_mz := target_mz + greatest(floor_da::DOUBLE, target_mz * (ppm / 1e6))) END;

-- Calculate signed mass defect relative to the nearest integer mass in daltons.
CREATE MACRO main.chem_fractional_mass_defect(exact_mass) AS
CASE WHEN exact_mass > 0 AND isfinite(exact_mass::DOUBLE) THEN exact_mass::DOUBLE - round(exact_mass::DOUBLE) END;

-- Calculate Kendrick mass and its nearest-integer-minus-Kendrick defect for a user-specified repeat unit.
CREATE MACRO main.chem_kendrick(exact_mass, repeat_exact, repeat_nominal) AS
CASE WHEN exact_mass > 0 AND isfinite(exact_mass::DOUBLE) AND repeat_exact > 0 AND isfinite(repeat_exact::DOUBLE) AND repeat_nominal > 0 AND isfinite(repeat_nominal::DOUBLE)
          AND repeat_nominal = trunc(repeat_nominal) THEN (
    SELECT struct_pack(mass := km, defect := round(km) - km)
    FROM (SELECT exact_mass::DOUBLE * (repeat_nominal::DOUBLE / repeat_exact) AS km) scaled) END;

-- Predict the m/z spacing for a chosen isotope mass difference and either polarity of integer charge.
CREATE MACRO main.chem_isotope_spacing(isotope_delta_da, charge) AS
CASE WHEN isotope_delta_da > 0 AND isfinite(isotope_delta_da::DOUBLE) AND charge <> 0 AND charge = trunc(charge) AND isfinite(charge::DOUBLE)
     THEN isotope_delta_da / abs(charge::DOUBLE) END;

-- Compute midpoint m/z divided by peak separation to compare closely spaced candidate masses.
CREATE MACRO main.chem_pair_resolving_power(mz_a, mz_b) AS
CASE WHEN mz_a > 0 AND isfinite(mz_a::DOUBLE) AND mz_b > 0 AND isfinite(mz_b::DOUBLE) AND mz_a <> mz_b
     THEN (mz_a / 2.0 + mz_b / 2.0) / abs(mz_a::DOUBLE - mz_b::DOUBLE) END;

-- Calculate neutral loss in daltons for precursor and product ions with the same charge and adduct.
CREATE MACRO main.chem_neutral_loss_da(precursor_mz, product_mz, charge) AS
CASE WHEN precursor_mz > 0 AND isfinite(precursor_mz::DOUBLE) AND product_mz > 0 AND isfinite(product_mz::DOUBLE) AND product_mz <= precursor_mz
          AND charge <> 0 AND charge = trunc(charge) AND isfinite(charge::DOUBLE)
     THEN (precursor_mz::DOUBLE - product_mz) * abs(charge::DOUBLE) END;

-- Return the positive base peak with its m/z, intensity and one-based input position. Ties use input order.
CREATE MACRO main.chem_base_peak(mzs, intensities) AS
CASE WHEN len(mzs) = len(intensities) AND len(list_filter(mzs, lambda v: v IS NULL OR NOT isfinite(v::DOUBLE) OR v <= 0)) = 0
          AND intensities IS NOT NULL AND len(list_filter(intensities, lambda v: v IS NULL OR NOT isfinite(v::DOUBLE) OR v < 0)) = 0 AND list_max(intensities) > 0 THEN (
    SELECT struct_pack(mz := mz, intensity := intensity, "position" := peak_index) FROM (SELECT unnest(mzs::DOUBLE[]) AS mz, unnest(intensities::DOUBLE[]) AS intensity,
                 generate_subscripts(mzs, 1) AS peak_index) peaks
    ORDER BY intensity DESC, peak_index LIMIT 1) END;

-- Scale peak intensities so the largest is 100. The order and zeros are preserved.
CREATE MACRO main.chem_normalize_peaks(intensities) AS
CASE WHEN intensities IS NOT NULL AND len(list_filter(intensities, lambda v: v IS NULL OR NOT isfinite(v::DOUBLE) OR v < 0)) = 0 THEN
    list_transform(intensities, lambda v: coalesce(v::DOUBLE / nullif(list_max(intensities), 0), 0.0) * 100)
END;

-- Compute the intensity-weighted mean m/z. An empty or zero-intensity spectrum has no centroid.
CREATE MACRO main.chem_spectral_centroid(mzs, intensities) AS
CASE WHEN len(mzs) = len(intensities) AND len(list_filter(mzs, lambda v: v IS NULL OR NOT isfinite(v::DOUBLE) OR v <= 0)) = 0
          AND intensities IS NOT NULL AND len(list_filter(intensities, lambda v: v IS NULL OR NOT isfinite(v::DOUBLE) OR v < 0)) = 0 THEN (
    SELECT sum(mz * (weight / total)) FROM (
        SELECT mz, weight, sum(weight) OVER () AS total
        FROM (SELECT mz, intensity / nullif(max(intensity) OVER (), 0) AS weight FROM (SELECT unnest(mzs::DOUBLE[]) AS mz, unnest(intensities::DOUBLE[]) AS intensity,
                 generate_subscripts(mzs, 1) AS peak_index) peaks) weighted
    ) normalized) END;

-- Return Shannon entropy in natural-log units from the positive intensity fractions.
CREATE MACRO main.chem_spectral_entropy(intensities) AS
CASE WHEN intensities IS NOT NULL AND len(list_filter(intensities, lambda v: v IS NULL OR NOT isfinite(v::DOUBLE) OR v < 0)) = 0 THEN (
    SELECT -sum(p * ln(p)) FROM (
        SELECT scaled / sum(scaled) OVER () AS p FROM (
            SELECT v::DOUBLE / max(v) OVER () AS scaled FROM unnest(intensities) sample(v) WHERE v > 0
        ) normalized
    ) probabilities) END;

-- Select the strongest positive peaks with stable ties and original one-based positions.
CREATE MACRO main.chem_top_peaks(mzs, intensities, n_peaks) AS
CASE WHEN len(mzs) = len(intensities) AND len(list_filter(mzs, lambda v: v IS NULL OR NOT isfinite(v::DOUBLE) OR v <= 0)) = 0
          AND intensities IS NOT NULL AND len(list_filter(intensities, lambda v: v IS NULL OR NOT isfinite(v::DOUBLE) OR v < 0)) = 0 AND n_peaks >= 0 AND n_peaks = trunc(n_peaks) AND isfinite(n_peaks::DOUBLE) THEN (
    SELECT coalesce(list(struct_pack(mz := mz, intensity := intensity, "position" := peak_index)
                         ORDER BY intensity DESC, peak_index), [])
    FROM (SELECT *, row_number() OVER (ORDER BY intensity DESC, peak_index) AS ranking FROM (SELECT unnest(mzs::DOUBLE[]) AS mz, unnest(intensities::DOUBLE[]) AS intensity,
                 generate_subscripts(mzs, 1) AS peak_index) peaks
          WHERE intensity > 0) ranked WHERE ranking <= n_peaks) END;

-- Compare intensities on already aligned bins using cosine similarity, with scaling before the dot product.
CREATE MACRO main.chem_aligned_spectral_cosine(a_values, b_values) AS
CASE WHEN len(a_values) = len(b_values) AND a_values IS NOT NULL AND len(list_filter(a_values, lambda v: v IS NULL OR NOT isfinite(v::DOUBLE) OR v < 0)) = 0
          AND b_values IS NOT NULL AND len(list_filter(b_values, lambda v: v IS NULL OR NOT isfinite(v::DOUBLE) OR v < 0)) = 0 THEN (
    SELECT sum(a * b) / nullif(sqrt(sum(a * a) * sum(b * b)), 0)
    FROM (SELECT unnest(a_values::DOUBLE[]) / nullif(list_max(a_values), 0) AS a,
                 unnest(b_values::DOUBLE[]) / nullif(list_max(b_values), 0) AS b) scaled) END;

-- Find the fewest strongest peaks that explain a requested fraction of total ion current.
CREATE MACRO main.chem_tic_peak_count(intensities, fraction) AS
CASE WHEN intensities IS NOT NULL AND len(list_filter(intensities, lambda v: v IS NULL OR NOT isfinite(v::DOUBLE) OR v < 0)) = 0 AND fraction BETWEEN 0 AND 1 THEN
    CASE WHEN fraction = 0 THEN 0 ELSE (
        SELECT min(ranking) FILTER (WHERE cumulative >= fraction * total) FROM (
            SELECT row_number() OVER w AS ranking, sum(weight) OVER w AS cumulative,
                   sum(weight) OVER (ORDER BY weight DESC, pos ROWS BETWEEN UNBOUNDED PRECEDING AND UNBOUNDED FOLLOWING) AS total
            FROM (SELECT v::DOUBLE / max(v) OVER () AS weight, pos FROM unnest(intensities) WITH ORDINALITY AS t(v,pos)
                  WHERE v > 0) scaled
            WINDOW w AS (ORDER BY weight DESC, pos ROWS UNBOUNDED PRECEDING)
        ) cumulative_ion_current) END END;
)ducksql";

} // namespace duckdb
