# DipGenie v2.1 performance

HG002, short reads (SR) and Hi-C at 2×–Total. Chromosome 1: against VG and PanGenie genotypes phased by HapCUT2. MHC (cyclic graph): against VG + HapCUT2, the only compared tool that takes a cyclic graph.

- **SV F1:** DipGenie is best at every depth on chromosome 1 and, with Hi-C, on the MHC.
- **SNP F1:** best up to 16× in both regions; above that, within 0.004 of the best pipeline.
- **Phasing (SR + Hi-C):** lowest switch and Hamming error at every depth. Chromosome-scale phase from 8× on chromosome 1 and 4× on the MHC.
- **Runtime (64 cores):** chromosome 1 in 2.5–5.6 h, the MHC in 1.8–3.3 min.

See also: [MHC gene recovery on four samples](data/docs/mhc_perf.md).

## 1. Chromosome 1

### Setup

Leave-one-out HPRC release 2 panel (HG002 removed; 461 haplotypes with CHM13). DipGenie: `--top-h 101`, `-R 2140`.

- **Reads:** Illumina 2×250 bp ([SRR11321732](https://www.ncbi.nlm.nih.gov/sra/SRR11321732)) and HPRC Hi-C 2×251 bp ([R1](https://s3-us-west-2.amazonaws.com/human-pangenomics/NHGRI_UCSC_panel/HG002/hpp_HG002_NA24385_son_v1/hic/HG002.HiC_2_NovaSeq_rep1_run2_S1_L001_R1_001.fastq.gz), [R2](https://s3-us-west-2.amazonaws.com/human-pangenomics/NHGRI_UCSC_panel/HG002/hpp_HG002_NA24385_son_v1/hic/HG002.HiC_2_NovaSeq_rep1_run2_S1_L001_R2_001.fastq.gz)), nested subsets; Total = 58.7× SR, 56.2× Hi-C.
- **Baselines:** [VG](https://github.com/vgteam/vg) and [PanGenie](https://github.com/eblerjana/pangenie) genotypes phased by [HapCUT2](https://github.com/vibansal/HapCUT2) (`extractHAIRS --indels 1`).

- **Metrics:** SNP F1 ([`hap.py`](https://github.com/Illumina/hap.py)) and SV F1 ([`truvari`](https://github.com/ACEnglish/truvari)) against GIAB v5.0q; switch and Hamming error ([`yak trioeval`](https://github.com/lh3/yak)) against [HG002 Q100](https://github.com/marbl/hg002). Hamming error near 50% means unoriented phase blocks.

VG and PanGenie include HapCUT2 phasing (read alignment, fragment extraction and HapCUT2; HapCUT2 itself takes at most 10 minutes and 2.3 GiB). Best per depth in bold.

### Accuracy, short reads + Hi-C

<table>
<thead>
<tr><th rowspan="2">Depth</th><th colspan="3">SNP F1</th><th colspan="3">SV F1</th><th colspan="3">Switch error (%)</th><th colspan="3">Hamming error (%)</th></tr>
<tr><th>VG</th><th>PanGenie</th><th>DipGenie</th><th>VG</th><th>PanGenie</th><th>DipGenie</th><th>VG</th><th>PanGenie</th><th>DipGenie</th><th>VG</th><th>PanGenie</th><th>DipGenie</th></tr>
</thead>
<tbody>
<tr><td>2×</td><td align="right">0.3702</td><td align="right">0.7690</td><td align="right"><b>0.9323</b></td><td align="right">0.5959</td><td align="right">0.5607</td><td align="right"><b>0.7953</b></td><td align="right">16.69</td><td align="right">24.47</td><td align="right"><b>5.68</b></td><td align="right">49.93</td><td align="right">49.79</td><td align="right"><b>47.02</b></td></tr>
<tr><td>4×</td><td align="right">0.7603</td><td align="right">0.8606</td><td align="right"><b>0.9468</b></td><td align="right">0.7049</td><td align="right">0.5849</td><td align="right"><b>0.8054</b></td><td align="right">22.36</td><td align="right">24.18</td><td align="right"><b>5.35</b></td><td align="right">49.77</td><td align="right">49.47</td><td align="right"><b>41.46</b></td></tr>
<tr><td>8×</td><td align="right">0.9040</td><td align="right">0.9275</td><td align="right"><b>0.9521</b></td><td align="right">0.7511</td><td align="right">0.6117</td><td align="right"><b>0.8102</b></td><td align="right">19.66</td><td align="right">20.70</td><td align="right"><b>5.22</b></td><td align="right">45.33</td><td align="right">37.51</td><td align="right"><b>8.91</b></td></tr>
<tr><td>16×</td><td align="right">0.9423</td><td align="right">0.9528</td><td align="right"><b>0.9554</b></td><td align="right">0.7762</td><td align="right">0.6383</td><td align="right"><b>0.8115</b></td><td align="right">13.00</td><td align="right">14.05</td><td align="right"><b>5.10</b></td><td align="right">14.75</td><td align="right">17.46</td><td align="right"><b>6.09</b></td></tr>
<tr><td>32×</td><td align="right">0.9530</td><td align="right"><b>0.9565</b></td><td align="right">0.9561</td><td align="right">0.7801</td><td align="right">0.6291</td><td align="right"><b>0.8067</b></td><td align="right">7.98</td><td align="right">8.62</td><td align="right"><b>5.00</b></td><td align="right">6.63</td><td align="right">7.82</td><td align="right"><b>4.59</b></td></tr>
<tr><td>Total</td><td align="right">0.9571</td><td align="right"><b>0.9595</b></td><td align="right">0.9568</td><td align="right">0.7842</td><td align="right">0.6242</td><td align="right"><b>0.8037</b></td><td align="right">5.60</td><td align="right">6.57</td><td align="right"><b>4.72</b></td><td align="right">4.59</td><td align="right">5.53</td><td align="right"><b>3.86</b></td></tr>
</tbody>
</table>

### Accuracy, short reads only

<table>
<thead>
<tr><th rowspan="2">Depth</th><th colspan="3">SNP F1</th><th colspan="3">SV F1</th><th colspan="3">Switch error (%)</th><th colspan="3">Hamming error (%)</th></tr>
<tr><th>VG</th><th>PanGenie</th><th>DipGenie</th><th>VG</th><th>PanGenie</th><th>DipGenie</th><th>VG</th><th>PanGenie</th><th>DipGenie</th><th>VG</th><th>PanGenie</th><th>DipGenie</th></tr>
</thead>
<tbody>
<tr><td>2×</td><td align="right">0.3702</td><td align="right">0.7690</td><td align="right"><b>0.9324</b></td><td align="right">0.5959</td><td align="right">0.5629</td><td align="right"><b>0.7965</b></td><td align="right">16.69</td><td align="right">23.95</td><td align="right"><b>5.44</b></td><td align="right">49.93</td><td align="right">49.79</td><td align="right"><b>45.20</b></td></tr>
<tr><td>4×</td><td align="right">0.7603</td><td align="right">0.8606</td><td align="right"><b>0.9475</b></td><td align="right">0.7052</td><td align="right">0.5855</td><td align="right"><b>0.8134</b></td><td align="right">22.32</td><td align="right">23.81</td><td align="right"><b>4.65</b></td><td align="right">49.79</td><td align="right">49.66</td><td align="right"><b>47.57</b></td></tr>
<tr><td>8×</td><td align="right">0.9040</td><td align="right">0.9275</td><td align="right"><b>0.9523</b></td><td align="right">0.7514</td><td align="right">0.6135</td><td align="right"><b>0.8119</b></td><td align="right">20.05</td><td align="right">20.90</td><td align="right"><b>4.48</b></td><td align="right"><b>49.60</b></td><td align="right">49.70</td><td align="right">49.67</td></tr>
<tr><td>16×</td><td align="right">0.9423</td><td align="right">0.9528</td><td align="right"><b>0.9555</b></td><td align="right">0.7786</td><td align="right">0.6321</td><td align="right"><b>0.8183</b></td><td align="right">17.81</td><td align="right">18.37</td><td align="right"><b>4.40</b></td><td align="right">49.79</td><td align="right">49.92</td><td align="right"><b>48.76</b></td></tr>
<tr><td>32×</td><td align="right">0.9530</td><td align="right"><b>0.9565</b></td><td align="right">0.9556</td><td align="right">0.7838</td><td align="right">0.6323</td><td align="right"><b>0.8112</b></td><td align="right">16.44</td><td align="right">16.75</td><td align="right"><b>4.42</b></td><td align="right">49.56</td><td align="right">49.69</td><td align="right"><b>48.36</b></td></tr>
<tr><td>Total</td><td align="right">0.9571</td><td align="right"><b>0.9595</b></td><td align="right">0.9562</td><td align="right">0.7847</td><td align="right">0.6325</td><td align="right"><b>0.8065</b></td><td align="right">15.42</td><td align="right">15.92</td><td align="right"><b>4.47</b></td><td align="right">49.64</td><td align="right">49.62</td><td align="right"><b>47.47</b></td></tr>
</tbody>
</table>

### Runtime and memory, short reads + Hi-C

<table>
<thead>
<tr><th rowspan="2">Depth</th><th colspan="3">Wall-clock time (h:mm:ss)</th><th colspan="3">Peak memory (GiB)</th></tr>
<tr><th>VG</th><th>PanGenie</th><th>DipGenie</th><th>VG</th><th>PanGenie</th><th>DipGenie</th></tr>
</thead>
<tbody>
<tr><td>2×</td><td align="right">0:14:03</td><td align="right">0:10:02</td><td align="right">2:28:45</td><td align="right">39.6</td><td align="right">39.5</td><td align="right">236.0</td></tr>
<tr><td>4×</td><td align="right">0:14:55</td><td align="right">0:11:51</td><td align="right">2:28:57</td><td align="right">48.8</td><td align="right">48.7</td><td align="right">243.0</td></tr>
<tr><td>8×</td><td align="right">0:17:31</td><td align="right">0:14:12</td><td align="right">2:54:17</td><td align="right">61.7</td><td align="right">61.7</td><td align="right">257.1</td></tr>
<tr><td>16×</td><td align="right">0:21:10</td><td align="right">0:20:09</td><td align="right">3:36:30</td><td align="right">85.8</td><td align="right">86.1</td><td align="right">275.7</td></tr>
<tr><td>32×</td><td align="right">0:32:10</td><td align="right">0:28:23</td><td align="right">4:34:33</td><td align="right">131.5</td><td align="right">131.5</td><td align="right">304.4</td></tr>
<tr><td>Total</td><td align="right">0:44:03</td><td align="right">0:42:58</td><td align="right">5:36:35</td><td align="right">136.4</td><td align="right">136.0</td><td align="right">299.2</td></tr>
</tbody>
</table>

### Runtime and memory, short reads only

<table>
<thead>
<tr><th rowspan="2">Depth</th><th colspan="3">Wall-clock time (h:mm:ss)</th><th colspan="3">Peak memory (GiB)</th></tr>
<tr><th>VG</th><th>PanGenie</th><th>DipGenie</th><th>VG</th><th>PanGenie</th><th>DipGenie</th></tr>
</thead>
<tbody>
<tr><td>2×</td><td align="right">0:12:39</td><td align="right">0:08:58</td><td align="right">2:36:16</td><td align="right">39.6</td><td align="right">39.5</td><td align="right">231.4</td></tr>
<tr><td>4×</td><td align="right">0:13:08</td><td align="right">0:10:06</td><td align="right">2:37:11</td><td align="right">48.8</td><td align="right">48.7</td><td align="right">245.3</td></tr>
<tr><td>8×</td><td align="right">0:13:41</td><td align="right">0:09:38</td><td align="right">2:39:14</td><td align="right">61.7</td><td align="right">61.7</td><td align="right">249.7</td></tr>
<tr><td>16×</td><td align="right">0:15:08</td><td align="right">0:11:24</td><td align="right">2:47:24</td><td align="right">85.8</td><td align="right">86.1</td><td align="right">264.2</td></tr>
<tr><td>32×</td><td align="right">0:18:36</td><td align="right">0:15:06</td><td align="right">2:52:18</td><td align="right">131.5</td><td align="right">131.5</td><td align="right">269.9</td></tr>
<tr><td>Total</td><td align="right">0:24:01</td><td align="right">0:20:30</td><td align="right">3:03:44</td><td align="right">136.4</td><td align="right">136.0</td><td align="right">297.6</td></tr>
</tbody>
</table>

64 physical cores (Xeon Platinum 8592+), DipGenie on one NUMA node. Wall-clock time from reads to phased VCF; indexing and evaluation excluded.

### Approximation ratio

Upper bound on the distance from the optimum of the objective (1 = optimal), from `run.tsv`.

| Depth | Short reads + Hi-C | Short reads only |
|:--|--:|--:|
| 2× | 1.0346 | 1.0351 |
| 4× | 1.0276 | 1.0289 |
| 8× | 1.0230 | 1.0252 |
| 16× | 1.0209 | 1.0232 |
| 32× | 1.0185 | 1.0194 |
| Total | 1.0175 | 1.0177 |

[Scripts to reproduce these results](data/expts/Reproduce/Chromosome_1).

## 2. MHC

### Setup

Region chr6:28,381,555–33,301,857 (CHM13, 4.9 Mb). Cyclic [PGGB](https://github.com/pangenome/pggb) graph of 108 haplotypes plus CHM13 (HG002 excluded); the haplotypes were extracted by [Mishra et al. 2026](https://doi.org/10.64898/2026.11.15.766871) ([Zenodo 24690644](https://zenodo.org/records/24690644)) from the long-read assemblies of 54 individuals ([Logsdon et al. 2025](https://doi.org/10.1038/s41586-025-09140-6)). Only VG among the compared tools takes a cyclic graph. Read pairs with both mates inside the MHC, from the same short-read and Hi-C data as chromosome 1, subsampled by aligned depth. DipGenie: `--top-h 101`, `-R 18`. Both methods call variants from their haplotypes with [PAV](https://github.com/EichlerLab/pav), merging calls of the two haplotypes only when identical (`nr::exact:match`); HapCUT2 then phases the VG calls. Metrics as for chromosome 1. Best per depth in bold.

### Accuracy, short reads + Hi-C

<table>
<thead>
<tr><th rowspan="2">Depth</th><th colspan="2">SNP F1</th><th colspan="2">SV F1</th><th colspan="2">Switch error (%)</th><th colspan="2">Hamming error (%)</th></tr>
<tr><th>VG</th><th>DipGenie</th><th>VG</th><th>DipGenie</th><th>VG</th><th>DipGenie</th><th>VG</th><th>DipGenie</th></tr>
</thead>
<tbody>
<tr><td>2×</td><td align="right">0.3380</td><td align="right"><b>0.9594</b></td><td align="right">0.5047</td><td align="right"><b>0.8442</b></td><td align="right">7.66</td><td align="right"><b>1.75</b></td><td align="right">44.10</td><td align="right"><b>43.28</b></td></tr>
<tr><td>4×</td><td align="right">0.8873</td><td align="right"><b>0.9825</b></td><td align="right">0.8714</td><td align="right"><b>0.9097</b></td><td align="right">12.28</td><td align="right"><b>1.76</b></td><td align="right">26.28</td><td align="right"><b>4.60</b></td></tr>
<tr><td>8×</td><td align="right">0.9774</td><td align="right"><b>0.9836</b></td><td align="right">0.8904</td><td align="right"><b>0.9215</b></td><td align="right">8.97</td><td align="right"><b>2.02</b></td><td align="right">12.91</td><td align="right"><b>2.44</b></td></tr>
<tr><td>16×</td><td align="right">0.9825</td><td align="right"><b>0.9857</b></td><td align="right">0.8846</td><td align="right"><b>0.9276</b></td><td align="right">6.28</td><td align="right"><b>1.99</b></td><td align="right">6.99</td><td align="right"><b>1.85</b></td></tr>
<tr><td>32×</td><td align="right"><b>0.9868</b></td><td align="right">0.9857</td><td align="right">0.8969</td><td align="right"><b>0.9276</b></td><td align="right">4.76</td><td align="right"><b>1.96</b></td><td align="right">4.65</td><td align="right"><b>1.77</b></td></tr>
<tr><td>Total</td><td align="right"><b>0.9879</b></td><td align="right">0.9878</td><td align="right">0.9028</td><td align="right"><b>0.9339</b></td><td align="right">3.20</td><td align="right"><b>1.54</b></td><td align="right">2.64</td><td align="right"><b>1.45</b></td></tr>
</tbody>
</table>

### Accuracy, short reads only

<table>
<thead>
<tr><th rowspan="2">Depth</th><th colspan="2">SNP F1</th><th colspan="2">SV F1</th><th colspan="2">Switch error (%)</th><th colspan="2">Hamming error (%)</th></tr>
<tr><th>VG</th><th>DipGenie</th><th>VG</th><th>DipGenie</th><th>VG</th><th>DipGenie</th><th>VG</th><th>DipGenie</th></tr>
</thead>
<tbody>
<tr><td>2×</td><td align="right">0.3380</td><td align="right"><b>0.9547</b></td><td align="right">0.5047</td><td align="right"><b>0.8442</b></td><td align="right">7.66</td><td align="right"><b>1.58</b></td><td align="right"><b>44.10</b></td><td align="right">47.43</td></tr>
<tr><td>4×</td><td align="right">0.8873</td><td align="right"><b>0.9820</b></td><td align="right">0.8714</td><td align="right"><b>0.9097</b></td><td align="right">14.03</td><td align="right"><b>1.49</b></td><td align="right">48.55</td><td align="right"><b>34.92</b></td></tr>
<tr><td>8×</td><td align="right">0.9774</td><td align="right"><b>0.9854</b></td><td align="right">0.8904</td><td align="right"><b>0.9278</b></td><td align="right">11.45</td><td align="right"><b>1.52</b></td><td align="right">43.01</td><td align="right"><b>23.56</b></td></tr>
<tr><td>16×</td><td align="right">0.9825</td><td align="right"><b>0.9857</b></td><td align="right">0.8846</td><td align="right"><b>0.9276</b></td><td align="right">8.25</td><td align="right"><b>1.72</b></td><td align="right"><b>42.32</b></td><td align="right">47.91</td></tr>
<tr><td>32×</td><td align="right"><b>0.9868</b></td><td align="right">0.9857</td><td align="right">0.8969</td><td align="right"><b>0.9276</b></td><td align="right">7.75</td><td align="right"><b>1.63</b></td><td align="right">49.32</td><td align="right"><b>21.52</b></td></tr>
<tr><td>Total</td><td align="right"><b>0.9879</b></td><td align="right">0.9878</td><td align="right">0.9028</td><td align="right"><b>0.9339</b></td><td align="right">7.10</td><td align="right"><b>1.48</b></td><td align="right">49.70</td><td align="right"><b>24.64</b></td></tr>
</tbody>
</table>

### Runtime and memory

DipGenie: inference; VG: k-mer counting and haplotype sampling (short reads only, the same in both settings). Variant calling, read alignment and HapCUT2 are not included; HapCUT2 on the largest data set (Total, SR + Hi-C) takes 1.4 minutes and 0.2 GiB. 64 cores.

| Depth | VG time | VG RSS (GiB) | DipGenie time, SR + Hi-C | RSS (GiB) | DipGenie time, SR only | RSS (GiB) |
|:--|--:|--:|--:|--:|--:|--:|
| 2× | 0:00:05 | 0.6 | 0:01:56 | 6.5 | 0:01:58 | 6.4 |
| 4× | 0:00:05 | 0.7 | 0:02:23 | 7.3 | 0:02:26 | 7.0 |
| 8× | 0:00:05 | 0.7 | 0:02:43 | 7.8 | 0:02:45 | 7.5 |
| 16× | 0:00:05 | 0.7 | 0:02:53 | 7.9 | 0:02:53 | 7.9 |
| 32× | 0:00:05 | 1.2 | 0:03:16 | 9.3 | 0:02:40 | 8.2 |
| Total | 0:00:05 | 2.3 | 0:03:26 | 8.9 | 0:03:06 | 8.6 |

### Approximation ratio

Upper bound on the distance from the optimum of the objective (1 = optimal).

| Depth | Short reads + Hi-C | Short reads only |
|:--|--:|--:|
| 2× | 1.0410 | 1.0418 |
| 4× | 1.0336 | 1.0341 |
| 8× | 1.0289 | 1.0295 |
| 16× | 1.0322 | 1.0331 |
| 32× | 1.0318 | 1.0321 |
| Total | 1.0324 | 1.0323 |

### Recombination bound and linkage weight

R follows from N<sub>e</sub> (0.46 cM/Mb, 101 haplotypes); defaults N<sub>e</sub> = 9,809 (R = 18) and λ = 1. λ = 0 removes read-pair and Hi-C linkage from the objective. DipGenie, Total depth.

| N<sub>e</sub> | R | λ | SNP F1, SR + Hi-C | Hamming (%), SR + Hi-C | SNP F1, SR only | Hamming (%), SR only |
|--:|--:|--:|--:|--:|--:|--:|
| 622 | 2 | 1 | 0.7181 | 11.29 | 0.7181 | 40.56 |
| 2,500 | 4 | 1 | 0.8447 | 8.36 | 0.8322 | 37.85 |
| 5,000 | 8 | 1 | 0.9615 | 2.61 | 0.9615 | 33.55 |
| 7,500 | 14 | 1 | 0.9833 | 1.67 | 0.9833 | 33.45 |
| 9,809 | 18 | 1 | 0.9878 | 1.45 | 0.9878 | 24.64 |
| 9,809 | 18 | 0 | 0.9857 | 48.10 | 0.9857 | 48.10 |
| 9,809 | 18 | 1/2 | 0.9878 | 1.46 | 0.9878 | 36.58 |
| 9,809 | 18 | 3/2 | 0.9878 | 1.45 | 0.9878 | 36.58 |

[Scripts to reproduce these results](data/expts/Reproduce/MHC).
