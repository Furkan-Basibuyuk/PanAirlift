#!/usr/bin/env python3
"""
GAF Handler - Graph Alignment Format reader/writer
"""


class GAFAlignment:
    """Single GAF alignment record"""
    
    __slots__ = ('query_name', 'query_length', 'query_start', 'query_end',
                 'strand', 'path', 'path_length', 'path_start', 'path_end',
                 'num_matches', 'block_length', 'mapq', 'tags')
    
    def __init__(self, line=None):
        """Parse GAF line or create empty alignment"""
        if line:
            self._parse(line)
        else:
            self.query_name = ''
            self.query_length = 0
            self.query_start = 0
            self.query_end = 0
            self.strand = '+'
            self.path = ''
            self.path_length = 0
            self.path_start = 0
            self.path_end = 0
            self.num_matches = 0
            self.block_length = 0
            self.mapq = 0
            self.tags = {}
    
    def _parse(self, line):
        """Parse GAF line"""
        fields = line.strip().split('\t')
        
        if len(fields) < 12:
            raise ValueError(f"Invalid GAF: expected ≥12 fields, got {len(fields)}")
        
        self.query_name = fields[0]
        self.query_length = self._int(fields[1])
        self.query_start = self._int(fields[2])
        self.query_end = self._int(fields[3])
        self.strand = fields[4] if fields[4] != '*' else '+'
        self.path = fields[5]
        self.path_length = self._int(fields[6])
        self.path_start = self._int(fields[7])
        self.path_end = self._int(fields[8])
        self.num_matches = self._int(fields[9])
        self.block_length = self._int(fields[10])
        self.mapq = self._int(fields[11])
        
        # Parse optional tags
        self.tags = {}
        for field in fields[12:]:
            if ':' in field:
                parts = field.split(':', 2)
                if len(parts) == 3:
                    self.tags[parts[0]] = parts[2]
    
    def _int(self, value, default=0):
        """Parse integer, return default if * or invalid"""
        if value == '*' or value == '':
            return default
        try:
            return int(value)
        except ValueError:
            return default
    
    def get_path_nodes(self):
        """
        Extract nodes from path string
        Path format: >node1>node2<node3 (> forward, < reverse)
        
        Returns:
            List of (node_name, orientation) tuples
        """
        nodes = []
        current = ''
        orient = None
        
        for char in self.path:
            if char in '><':
                if current:
                    nodes.append((current, orient))
                current = ''
                orient = '+' if char == '>' else '-'
            else:
                current += char
        
        if current:
            nodes.append((current, orient))
        
        return nodes
    
    def set_path_from_nodes(self, nodes):
        """
        Build path string from nodes
        
        Args:
            nodes: List of (node_name, orientation) tuples
        """
        parts = []
        for node, orient in nodes:
            prefix = '>' if orient == '+' else '<'
            parts.append(f"{prefix}{node}")
        self.path = ''.join(parts)
    
    def is_unmapped(self):
        """Check if alignment is unmapped"""
        return self.path == '*' or self.path == ''
    
    def to_gaf_line(self):
        """Convert to GAF format line"""
        fields = [
            self.query_name,
            str(self.query_length),
            str(self.query_start),
            str(self.query_end),
            self.strand,
            self.path,
            str(self.path_length),
            str(self.path_start),
            str(self.path_end),
            str(self.num_matches),
            str(self.block_length),
            str(self.mapq)
        ]
        
        # Add optional tags
        for tag, value in self.tags.items():
            fields.append(f"{tag}:Z:{value}")
        
        return '\t'.join(fields)
    
    def __str__(self):
        return f"GAF({self.query_name}: {len(self.get_path_nodes())} nodes, mapq={self.mapq})"


class GAFReader:
    """Iterator for reading GAF files"""
    
    def __init__(self, filepath, skip_unmapped=True):
        """
        Initialize GAF reader
        
        Args:
            filepath: Path to GAF file
            skip_unmapped: Skip unmapped reads (path='*')
        """
        self.filepath = filepath
        self.skip_unmapped = skip_unmapped
    
    def __iter__(self):
        """Iterate over GAF records"""
        with open(self.filepath, 'r') as f:
            for line_num, line in enumerate(f, 1):
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                
                try:
                    aln = GAFAlignment(line)
                    
                    if self.skip_unmapped and aln.is_unmapped():
                        continue
                    
                    yield aln
                    
                except ValueError as e:
                    print(f"Warning: Line {line_num}: {e}")
                    continue
    
    def count(self):
        """Count total alignments"""
        return sum(1 for _ in self)


class GAFWriter:
    """Writer for GAF files"""
    
    def __init__(self, filepath):
        """Initialize GAF writer"""
        self.filepath = filepath
        self._file = None
    
    def __enter__(self):
        self._file = open(self.filepath, 'w')
        # Write header
        self._file.write("# GAF file created by AirLift\n")
        self._file.write("# Format: GAF v1.0\n")
        return self
    
    def __exit__(self, *args):
        if self._file:
            self._file.close()
    
    def write(self, alignment):
        """Write GAFAlignment to file"""
        if not self._file:
            raise RuntimeError("Writer not opened (use 'with' statement)")
        self._file.write(alignment.to_gaf_line() + '\n')
    
    def write_comment(self, comment):
        """Write comment line"""
        if not self._file:
            raise RuntimeError("Writer not opened (use 'with' statement)")
        self._file.write(f"# {comment}\n")


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) < 2:
        print("Usage: gaf_handler.py <gaf_file>")
        sys.exit(1)
    
    reader = GAFReader(sys.argv[1])
    
    total = 0
    mapped = 0
    total_nodes = 0
    
    for aln in reader:
        total += 1
        if not aln.is_unmapped():
            mapped += 1
            total_nodes += len(aln.get_path_nodes())
    
    print(f"Total alignments: {total}")
    print(f"Mapped: {mapped}")
    print(f"Total nodes referenced: {total_nodes}")
    if mapped > 0:
        print(f"Avg nodes per alignment: {total_nodes/mapped:.1f}")








