"""Select recorded populations without recalculating filtering or statistics."""

def population_reads(barcode, population):
    if population == 'before':
        source = barcode.metrics.get('imported_read_records')
        return barcode.reads if source and source.population == 'detected_summary_records' else None
    source = barcode.metrics.get('filtered_length_records')
    if not source or source.status != 'available':
        return None
    by_id = {read.id: read for read in barcode.reads}
    return [by_id.get(row['read_id']) for row in source.value]
