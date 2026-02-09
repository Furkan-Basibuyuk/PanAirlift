#!/usr/bin/env python3
"""
GFA Parser - Graphical Fragment Assembly Format
Supports GFA1, GFA2, and rGFA (with linear coordinates)
"""

import gzip
from collections import defaultdict


class GFASegment:
    """Graph segment (node)"""
    
    __slots__ = ('name', 'sequence', 'length', 'tags', 
                 'linear_chrom', 'linear_start', 'linear_end')
    
    def __init__(self, name, sequence='', length=None, tags=None):
        self.name = name
        self.sequence = sequence
        self.length = length if length is not None else len(sequence)
        self.tags = tags or {}
        
        # Linear coordinates (for rGFA)
        self.linear_chrom = None
        self.linear_start = None
        self.linear_end = None
    
    def set_linear_coords(self, chrom, start, end):
        """Set linear reference coordinates"""
        self.linear_chrom = chrom
        self.linear_start = start
        self.linear_end = end
    
    def has_linear_coords(self):
        """Check if has linear coordinates"""
        return self.linear_chrom is not None
    
    def __repr__(self):
        return f"Segment({self.name}, {self.length}bp)"


class GFALink:
    """Graph edge between segments"""
    
    __slots__ = ('from_seg', 'from_orient', 'to_seg', 'to_orient', 'overlap')
    
    def __init__(self, from_seg, from_orient, to_seg, to_orient, overlap='0M'):
        self.from_seg = from_seg
        self.from_orient = from_orient
        self.to_seg = to_seg
        self.to_orient = to_orient
        self.overlap = overlap
    
    def __repr__(self):
        return f"Link({self.from_seg}{self.from_orient}→{self.to_seg}{self.to_orient})"


class GFAPath:
    """Graph path through segments"""
    
    __slots__ = ('name', 'segments', 'overlaps')
    
    def __init__(self, name, segments, overlaps=None):
        """
        Args:
            name: Path name
            segments: List of (segment_name, orientation) tuples
            overlaps: List of overlap CIGARs
        """
        self.name = name
        self.segments = segments
        self.overlaps = overlaps or []
    
    def __repr__(self):
        return f"Path({self.name}, {len(self.segments)} segments)"


class GFAGraph:
    """Complete GFA graph"""
    
    def __init__(self):
        self.version = 'GFA1'
        self.segments = {}  # name -> GFASegment
        self.links = []     # list of GFALink
        self.paths = {}     # name -> GFAPath
        self.header_tags = {}
        
        # Adjacency for traversal
        self.outgoing = defaultdict(list)  # from -> [(to, from_orient, to_orient)]
        self.incoming = defaultdict(list)  # to -> [(from, from_orient, to_orient)]
        
        # Index for linear coords
        self.chrom_segments = defaultdict(list)
    
    def add_segment(self, segment):
        """Add segment to graph"""
        self.segments[segment.name] = segment
        
        if segment.has_linear_coords():
            self.chrom_segments[segment.linear_chrom].append(segment.name)
    
    def add_link(self, link):
        """Add link to graph"""
        self.links.append(link)
        self.outgoing[link.from_seg].append((link.to_seg, link.from_orient, link.to_orient))
        self.incoming[link.to_seg].append((link.from_seg, link.from_orient, link.to_orient))
    
    def add_path(self, path):
        """Add path to graph"""
        self.paths[path.name] = path
    
    def get_segment(self, name):
        """Get segment by name"""
        return self.segments.get(name)
    
    def get_statistics(self):
        """Get graph statistics"""
        total_len = sum(seg.length for seg in self.segments.values())
        has_linear = any(seg.has_linear_coords() for seg in self.segments.values())
        
        return {
            'version': self.version,
            'num_segments': len(self.segments),
            'num_links': len(self.links),
            'num_paths': len(self.paths),
            'total_sequence_length': total_len,
            'has_linear_coords': has_linear
        }
    
    def __repr__(self):
        return f"GFAGraph({len(self.segments)} segments, {len(self.links)} links, {len(self.paths)} paths)"


def reverse_complement(seq):
    """DNA reverse complement"""
    comp = {'A':'T', 'T':'A', 'G':'C', 'C':'G', 
            'a':'t', 't':'a', 'g':'c', 'c':'g',
            'N':'N', 'n':'n'}
    return ''.join(comp.get(b, 'N') for b in reversed(seq))


def parse_tags(fields):
    """Parse GFA tags (TAG:TYPE:VALUE)"""
    tags = {}
    for field in fields:
        if ':' in field:
            parts = field.split(':', 2)
            if len(parts) == 3:
                tags[parts[0]] = parts[2]
    return tags


def parse_gfa1_segment(fields):
    """Parse GFA1 segment: S <name> <seq> [tags]"""
    name = fields[1]
    sequence = fields[2] if fields[2] != '*' else ''
    tags = parse_tags(fields[3:])
    
    # Get length from LN tag if no sequence
    length = None
    if 'LN' in tags:
        length = int(tags['LN'])
    
    segment = GFASegment(name, sequence, length, tags)
    
    # Parse rGFA linear coords (SN:Z:chrom, SO:i:offset)
    if 'SN' in tags and 'SO' in tags:
        chrom = tags['SN']
        start = int(tags['SO'])
        end = start + segment.length
        segment.set_linear_coords(chrom, start, end)
    
    return segment


def parse_gfa1_link(fields):
    """Parse GFA1 link: L <from> <from_orient> <to> <to_orient> <overlap>"""
    return GFALink(
        from_seg=fields[1],
        from_orient=fields[2],
        to_seg=fields[3],
        to_orient=fields[4],
        overlap=fields[5] if len(fields) > 5 else '0M'
    )


def parse_gfa1_path(fields):
    """Parse GFA1 path: P <name> <segments> <overlaps>"""
    name = fields[1]
    seg_str = fields[2]
    
    # Parse segments (e.g., "seg1+,seg2-,seg3+")
    segments = []
    for part in seg_str.split(','):
        if part.endswith(('+', '-')):
            segments.append((part[:-1], part[-1]))
        else:
            segments.append((part, '+'))
    
    # Parse overlaps
    overlaps = []
    if len(fields) > 3 and fields[3] != '*':
        overlaps = fields[3].split(',')
    
    return GFAPath(name, segments, overlaps)


def parse_gfa_file(filepath, show_progress=False):
    """
    Parse GFA file (GFA1 or GFA2)
    
    Args:
        filepath: Path to GFA file (can be .gfa.gz)
        show_progress: Show progress output
        
    Returns:
        GFAGraph object
    """
    graph = GFAGraph()
    
    # Handle gzipped files
    if filepath.endswith('.gz'):
        opener = lambda: gzip.open(filepath, 'rt')
    else:
        opener = lambda: open(filepath, 'r')
    
    # Count lines for progress
    total_lines = 0
    if show_progress:
        with opener() as f:
            total_lines = sum(1 for line in f if line.strip() and not line.startswith('#'))
        print(f"Parsing {total_lines:,} records...")
    
    processed = 0
    last_percent = -1
    
    with opener() as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            
            processed += 1
            
            # Progress
            if show_progress and total_lines > 0:
                percent = int(processed * 100 / total_lines)
                if percent != last_percent and percent % 10 == 0:
                    print(f"  {percent}% ({processed:,}/{total_lines:,})")
                    last_percent = percent
            
            fields = line.split('\t')
            record_type = fields[0]
            
            try:
                if record_type == 'H':
                    # Header
                    tags = parse_tags(fields[1:])
                    graph.header_tags.update(tags)
                    if 'VN' in tags:
                        if tags['VN'].startswith('2'):
                            graph.version = 'GFA2'
                
                elif record_type == 'S':
                    # Segment
                    segment = parse_gfa1_segment(fields)
                    graph.add_segment(segment)
                
                elif record_type == 'L':
                    # Link
                    link = parse_gfa1_link(fields)
                    graph.add_link(link)
                
                elif record_type == 'P':
                    # Path
                    path = parse_gfa1_path(fields)
                    graph.add_path(path)
                
                elif record_type == 'W':
                    # Walk (rGFA)
                    if len(fields) >= 7:
                        # W <sample> <hap> <chrom> <start> <end> <path>
                        name = f"{fields[1]}#{fields[2]}#{fields[3]}"
                        path_str = fields[6]
                        segments = parse_path_string(path_str)
                        graph.add_path(GFAPath(name, segments))
                
            except Exception as e:
                if show_progress:
                    print(f"Warning: Line {line_num}: {e}")
                continue
    
    return graph


def parse_path_string(path_str):
    """
    Parse GAF/rGFA path string
    Example: ">s1>s2<s3" -> [('s1','+'), ('s2','+'), ('s3','-')]
    """
    segments = []
    current = ''
    orient = None
    
    for char in path_str:
        if char in '><':
            if current:
                segments.append((current, orient))
            current = ''
            orient = '+' if char == '>' else '-'
        else:
            current += char
    
    if current:
        segments.append((current, orient))
    
    return segments


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) < 2:
        print("Usage: gfa_parser.py <file.gfa>")
        sys.exit(1)
    
    graph = parse_gfa_file(sys.argv[1], show_progress=True)
    stats = graph.get_statistics()
    
    print(f"\n{'='*60}")
    print("GFA GRAPH STATISTICS")
    print(f"{'='*60}")
    print(f"Version: {stats['version']}")
    print(f"Segments: {stats['num_segments']:,}")
    print(f"Links: {stats['num_links']:,}")
    print(f"Paths: {stats['num_paths']:,}")
    print(f"Total sequence: {stats['total_sequence_length']:,} bp")
    print(f"Linear coords: {stats['has_linear_coords']}")
    print(f"{'='*60}")








