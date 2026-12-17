"""Identify an unavailable PAV comparison from its retained output files."""
import gzip
import hashlib
import copy
from pathlib import Path


def normalize_sv_f1(metrics):
    """Report zero F1 for a completed comparison with no true positives.

    Truvari can serialize the harmonic mean of zero precision and zero recall
    as null. Its retained counts distinguish this case from a failed caller.
    Preserve the raw summary and annotate the derived display value.
    """
    result = copy.deepcopy(metrics)
    counts = result.get('SV', {}).get('refined', {})
    if (result.get('SV_F1') is None
            and counts.get('TP-base') == 0 and counts.get('TP-comp') == 0
            and counts.get('FN', 0) > 0 and counts.get('FP', -1) >= 0):
        result['SV_F1_raw'] = None
        result['SV_F1'] = 0.0
        result['SV_F1_convention'] = (
            'Zero true positives against nonempty truth give F1 = 0. '
            'The original Truvari f1 field is retained in SV.refined.')
    return result


def audit_snp_denominator(metrics, evaluation, expected=15357):
    """Account for truth SNPs that vcfeval marks not assessed (BD=N)."""
    if 'SNP_counts' not in metrics:
        return metrics
    count = int(metrics['SNP_counts']['TRUTH.TOTAL'])
    if count == expected:
        return metrics
    import pysam
    path = Path(evaluation)/'happy.vcf.gz'
    positions = []
    with pysam.VariantFile(str(path)) as stream:
        for record in stream:
            truth = record.samples['TRUTH']
            if (truth.get('BVT') == 'SNP' and truth.get('BD') == 'N'
                    and 'CONF' in record.info.get('Regions', ())):
                positions.append([record.contig, record.pos])
    assert count + len(positions) == expected, (path, count, positions)
    metrics['SNP_not_assessed'] = dict(
        count=len(positions), positions_1based=positions,
        reason='vcfeval marked these truth SNPs BD=N (not assessed); hap.py excludes them from TRUTH.TOTAL.',
        fixed_truth_SNPs=expected, evaluated_truth_SNPs=count,
        comparison_vcf_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    return metrics


def pav_no_alignments(dest):
    dest = Path(dest)
    log = dest/'pav/pav.log'
    if not log.exists() or (dest/'pav/CALLED.json').exists():
        return None
    if 'No alignments to process' not in log.read_text():
        return None
    empty = []
    for hap in ('h1', 'h2'):
        path = dest/'pav/results/HG002/align/trim-tig'/f'aligned_tig_{hap}.bed.gz'
        if not path.exists():
            continue
        with gzip.open(path, 'rt') as stream:
            header = next(stream, '')
            if not header.startswith('#CHROM\t'):
                continue
            if not any(line.strip() for line in stream):
                empty.append(hap)
    if not empty:
        return None
    return dict(status='NO_CALLABLE_ASSEMBLY',
                reason='PAV has no retained alignments for at least one haplotype and did not produce a callset.',
                empty_alignment_haplotypes=empty,
                caller_log_sha256=hashlib.sha256(log.read_bytes()).hexdigest())
