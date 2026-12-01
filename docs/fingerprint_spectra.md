# Fingerprint and mass-spectrum SQL

These functions work in SQL after `LOAD ducksmiles`. Fingerprint pairs must have the same byte length and fingerprint definition. Spectrum intensity vectors contain finite nonnegative numbers. Paired vectors must have equal lengths. Invalid values return `NULL`. Peaks retain their original one-based positions.

### chem_fp_on_bits

Decode a fingerprint into zero-based ON-bit indices, least-significant bit first within each byte.

```sql
SELECT chem_fp_on_bits(unhex('8101'));
```

### chem_fp_from_bits

Pack bit indices into DuckSMILES byte order. Duplicate indices are harmless and the last byte is zero-padded. The width can range from 0 to 1,048,576 bits. An empty index list at width zero returns an empty BLOB.

```sql
SELECT chem_fp_from_bits([8,7,0,7], 9);
```

### chem_fp_contingency

Count shared ON, A-only, B-only and shared OFF bits for equal-length fingerprints.

```sql
SELECT chem_fp_contingency(unhex('03'), unhex('06'));
```

### chem_fp_hamming

Return the number of bit positions that differ between two fingerprints.

```sql
SELECT chem_fp_hamming(unhex('03'), unhex('06'));
```

### chem_fp_contains

Screen a candidate for every bit in a query fingerprint. This is a bit-containment test.

```sql
SELECT chem_fp_contains(unhex('0F'), unhex('05'));
```

### chem_fp_consensus

Build a consensus fingerprint from bits present in at least the requested fraction of equal-width inputs.

```sql
SELECT chem_fp_consensus([unhex('03'),unhex('06'),unhex('02')], 0.66);
```

### chem_fp_tanimoto_bound

Compute the largest possible Tanimoto score from two ON-bit counts for exact prefiltering. Two empty inputs give zero, matching the native scorer.

```sql
SELECT chem_fp_tanimoto_bound(6, 9);
```

### chem_mz_window

Build an inclusive m/z interval using the larger of the ppm tolerance and an absolute tolerance in daltons.

```sql
SELECT chem_mz_window(100.0, 10.0, 0.005);
```

### chem_fractional_mass_defect

Calculate signed mass defect relative to the nearest integer mass in daltons.

```sql
SELECT chem_fractional_mass_defect(100.875);
```

### chem_kendrick

Calculate Kendrick mass and its nearest-integer-minus-Kendrick defect for a user-specified repeat unit.

```sql
SELECT chem_kendrick(28.03130, 14.01565, 14);
```

### chem_isotope_spacing

Predict the m/z spacing for a chosen isotope mass difference and either polarity of integer charge.

```sql
SELECT chem_isotope_spacing(1.003355, -2);
```

### chem_pair_resolving_power

Compute midpoint m/z divided by peak separation to compare closely spaced candidate masses.

```sql
SELECT chem_pair_resolving_power(99.5, 100.5);
```

### chem_neutral_loss_da

Calculate neutral loss in daltons for precursor and product ions with the same charge and adduct.

```sql
SELECT chem_neutral_loss_da(200, 191, -2);
```

### chem_base_peak

Return the positive base peak with its m/z, intensity and one-based input position. Ties use input order.

```sql
SELECT chem_base_peak([20,10,30], [5,5,0]);
```

### chem_normalize_peaks

Scale peak intensities so the largest is 100. The order and zeros are preserved.

```sql
SELECT chem_normalize_peaks([0,3,6]);
```

### chem_spectral_centroid

Compute the intensity-weighted mean m/z. An empty or zero-intensity spectrum has no centroid.

```sql
SELECT chem_spectral_centroid([10,20],[1,3]);
```

### chem_spectral_entropy

Return Shannon entropy in natural-log units from the positive intensity fractions.

```sql
SELECT chem_spectral_entropy([5,5,0]);
```

### chem_top_peaks

Select the strongest positive peaks with stable ties and original one-based positions.

```sql
SELECT chem_top_peaks([10,20,30],[1,9,9],2);
```

### chem_aligned_spectral_cosine

Compare intensities on already aligned bins using cosine similarity, with scaling before the dot product.

```sql
SELECT chem_aligned_spectral_cosine([1,2,0],[2,4,0]);
```

### chem_tic_peak_count

Find the fewest strongest peaks that explain a requested fraction of total ion current.

```sql
SELECT chem_tic_peak_count([1,7,2],0.9);
```
