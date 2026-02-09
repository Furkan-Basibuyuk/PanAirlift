#!/usr/bin/env python3
"""
Advanced GAF Lifter - Handles complex mapping scenarios

Uses AdvancedGraphMapper for:
- Node splits (one segment maps to multiple new segments)
- Node merges (multiple segments map to one)
- Partial matches
- Different assemblies
"""

import sys
import os
from collections import defaultdict
from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional


@dataclass
class AdvancedLiftResult:
    """Result of advanced lifting"""
    query_name: str
    original_path: str
    new_path: str
    original_path_start: int
    original_path_end: int
    new_path_start: int
    new_path_end: int
    status: str  # 'ok', 'split', 'partial', 'unmapped', 'realign_needed'
    confidence: float
    notes: List[str]


class AdvancedGAFLifter:
    """
    Advanced GAF lifter that handles complex scenarios
    """
    
    def __init__(self, advanced_mapper, coordinate_mapper=None):
        """
        Initialize advanced lifter
        
        Args:
            advanced_mapper: AdvancedGraphMapper instance
            coordinate_mapper: CoordinateMapper instance (optional)
        """
        self.mapper = advanced_mapper
        self.coord_mapper = coordinate_mapper
        
        # Statistics
        self.stats = defaultdict(int)
    
    def lift_alignment(self, gaf_alignment):
        """
        Lift a single GAF alignment using advanced mapping
        
        Args:
            gaf_alignment: GAFAlignment object
            
        Returns:
            AdvancedLiftResult object
        """
        self.stats['total'] += 1
        
        # Parse path nodes
        old_nodes = gaf_alignment.get_path_nodes()
        
        if not old_nodes:
            self.stats['unmapped'] += 1
            return AdvancedLiftResult(
                query_name=gaf_alignment.query_name,
                original_path=gaf_alignment.path,
                new_path='',
                original_path_start=gaf_alignment.path_start,
                original_path_end=gaf_alignment.path_end,
                new_path_start=0,
                new_path_end=0,
                status='unmapped',
                confidence=0.0,
                notes=['No path nodes found']
            )
        
        # Translate each node
        new_nodes = []
        notes = []
        has_split = False
        has_unmapped = False
        total_confidence = 0.0
        
        for old_node, old_orient in old_nodes:
            mapping = self.mapper.segment_mappings.get(old_node)
            
            if not mapping or mapping.mapping_type == 'unmapped':
                has_unmapped = True
                notes.append(f"Node {old_node} unmapped")
                continue
            
            # Process mapped regions
            if mapping.mapping_type == 'split':
                has_split = True
                notes.append(f"Node {old_node} split into {len(mapping.regions)} regions")
            
            for new_seg, new_start, new_end, old_start, old_end, map_orient, identity in mapping.regions:
                # Combine orientations
                if old_orient == '+':
                    final_orient = map_orient
                else:
                    final_orient = '-' if map_orient == '+' else '+'
                
                new_nodes.append((new_seg, final_orient))
                total_confidence += identity
        
        # Remove duplicates while preserving order
        seen = set()
        unique_nodes = []
        for node in new_nodes:
            if node not in seen:
                seen.add(node)
                unique_nodes.append(node)
        new_nodes = unique_nodes
        
        # Build new path string
        if new_nodes:
            new_path = ''.join(
                ('>' if orient == '+' else '<') + name
                for name, orient in new_nodes
            )
        else:
            new_path = ''
        
        # Determine status and confidence
        if not new_nodes:
            status = 'unmapped'
            confidence = 0.0
            self.stats['unmapped'] += 1
        elif has_unmapped:
            status = 'partial'
            confidence = total_confidence / len(old_nodes) if old_nodes else 0
            self.stats['partial'] += 1
        elif has_split:
            status = 'split'
            confidence = total_confidence / len(new_nodes) if new_nodes else 0
            self.stats['split'] += 1
        else:
            status = 'ok'
            confidence = total_confidence / len(new_nodes) if new_nodes else 0
            self.stats['ok'] += 1
        
        # Calculate new coordinates
        new_path_start = gaf_alignment.path_start
        new_path_end = gaf_alignment.path_end
        
        # If we have coordinate mapper, use it for precise translation
        if self.coord_mapper and len(old_nodes) == 1:
            old_node, _ = old_nodes[0]
            translations = self.coord_mapper.translate_range(
                old_node, 
                gaf_alignment.path_start, 
                gaf_alignment.path_end
            )
            if translations:
                # Use first translation
                _, new_path_start, new_path_end, _ = translations[0]
        
        return AdvancedLiftResult(
            query_name=gaf_alignment.query_name,
            original_path=gaf_alignment.path,
            new_path=new_path,
            original_path_start=gaf_alignment.path_start,
            original_path_end=gaf_alignment.path_end,
            new_path_start=new_path_start,
            new_path_end=new_path_end,
            status=status,
            confidence=confidence,
            notes=notes
        )
    
    def lift_gaf_file(self, input_gaf, output_gaf, unmapped_file=None, show_progress=True):
        """
        Lift entire GAF file
        
        Args:
            input_gaf: Input GAF file path
            output_gaf: Output GAF file path
            unmapped_file: Optional file for unmapped/problematic alignments
            show_progress: Show progress
            
        Returns:
            Statistics dict
        """
        # Import here to avoid circular imports
        sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(__file__))))
        from src.io.gaf_handler import GAFReader, GAFAlignment
        
        print(f"\nAdvanced GAF Lifting...")
        print(f"  Input: {input_gaf}")
        print(f"  Output: {output_gaf}")
        
        # Count total
        reader = GAFReader(input_gaf, skip_unmapped=True)
        total = sum(1 for _ in reader)
        print(f"  Total alignments: {total:,}")
        
        # Process
        reader = GAFReader(input_gaf, skip_unmapped=True)
        unmapped_results = []
        
        processed = 0
        last_percent = -1
        
        with open(output_gaf, 'w') as f_out:
            f_out.write("# Advanced Lifted GAF file\n")
            f_out.write(f"# Source: {input_gaf}\n")
            f_out.write("# Method: Advanced mapping with split/merge handling\n")
            
            for aln in reader:
                result = self.lift_alignment(aln)
                
                if result.status in ('ok', 'split'):
                    # Create lifted alignment
                    lifted = GAFAlignment()
                    lifted.query_name = aln.query_name
                    lifted.query_length = aln.query_length
                    lifted.query_start = aln.query_start
                    lifted.query_end = aln.query_end
                    lifted.strand = aln.strand
                    lifted.path = result.new_path
                    lifted.path_length = aln.path_length
                    lifted.path_start = result.new_path_start
                    lifted.path_end = result.new_path_end
                    lifted.num_matches = aln.num_matches
                    lifted.block_length = aln.block_length
                    lifted.mapq = int(aln.mapq * result.confidence)  # Adjust MAPQ
                    lifted.tags = aln.tags.copy()
                    lifted.tags['LS'] = result.status.upper()
                    lifted.tags['LC'] = f"{result.confidence:.2f}"
                    
                    f_out.write(lifted.to_gaf_line() + '\n')
                
                elif result.status == 'partial':
                    # Write with warning
                    aln.tags['LS'] = 'PARTIAL'
                    aln.tags['LN'] = ';'.join(result.notes)
                    f_out.write(aln.to_gaf_line() + '\n')
                    unmapped_results.append(result)
                
                else:
                    unmapped_results.append(result)
                
                # Progress
                processed += 1
                if show_progress and total > 0:
                    percent = int(processed * 100 / total)
                    if percent != last_percent and percent % 10 == 0:
                        print(f"  {percent}% ({processed:,}/{total:,})")
                        last_percent = percent
        
        # Write unmapped
        if unmapped_file and unmapped_results:
            with open(unmapped_file, 'w') as f:
                f.write("# Unmapped/problematic alignments\n")
                f.write("# Format: query_name\tstatus\tconfidence\tnotes\n")
                for r in unmapped_results:
                    f.write(f"{r.query_name}\t{r.status}\t{r.confidence:.2f}\t{';'.join(r.notes)}\n")
        
        return self.get_statistics()
    
    def get_statistics(self):
        """Get lifting statistics"""
        total = self.stats['total']
        return {
            'total': total,
            'ok': self.stats['ok'],
            'split': self.stats['split'],
            'partial': self.stats['partial'],
            'unmapped': self.stats['unmapped'],
            'success_rate': (self.stats['ok'] + self.stats['split']) / total * 100 if total > 0 else 0
        }
    
    def print_statistics(self):
        """Print statistics"""
        stats = self.get_statistics()
        
        print(f"\n{'='*60}")
        print("ADVANCED LIFTING STATISTICS")
        print(f"{'='*60}")
        print(f"Total alignments:  {stats['total']:,}")
        print(f"OK (exact):        {stats['ok']:,}")
        print(f"Split:             {stats['split']:,}")
        print(f"Partial:           {stats['partial']:,}")
        print(f"Unmapped:          {stats['unmapped']:,}")
        print(f"Success rate:      {stats['success_rate']:.1f}%")
        print(f"{'='*60}\n")


def run_advanced_lift(source_gfa, target_gfa, input_gaf, output_gaf, 
                      unmapped_file=None, kmer_size=31, min_identity=0.9):
    """
    Run advanced GAF lifting
    
    Args:
        source_gfa: Source GFA file
        target_gfa: Target GFA file
        input_gaf: Input GAF file
        output_gaf: Output GAF file
        unmapped_file: Optional unmapped output file
        kmer_size: K-mer size for indexing
        min_identity: Minimum sequence identity
        
    Returns:
        Statistics dict
    """
    # Import modules
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(__file__))))
    from src.io.gfa_parser import parse_gfa_file
    from src.mapper.segment_mapper import AdvancedGraphMapper, CoordinateMapper
    
    print(f"\n{'='*70}")
    print("ADVANCED GAF LIFTING")
    print(f"{'='*70}")
    print(f"Source GFA:   {source_gfa}")
    print(f"Target GFA:   {target_gfa}")
    print(f"Input GAF:    {input_gaf}")
    print(f"Output GAF:   {output_gaf}")
    print(f"K-mer size:   {kmer_size}")
    print(f"Min identity: {min_identity}")
    print(f"{'='*70}\n")
    
    # Parse GFAs
    print("Parsing GFA files...")
    old_graph = parse_gfa_file(source_gfa, show_progress=False)
    new_graph = parse_gfa_file(target_gfa, show_progress=False)
    print(f"  Source: {len(old_graph.segments)} segments")
    print(f"  Target: {len(new_graph.segments)} segments")
    
    # Create advanced mapper
    print("\nCreating advanced mapper...")
    mapper = AdvancedGraphMapper(old_graph, new_graph, kmer_size)
    mapper.create_all_mappings(min_identity)
    
    # Create coordinate mapper
    coord_mapper = CoordinateMapper(mapper.segment_mappings)
    
    # Create lifter and process
    lifter = AdvancedGAFLifter(mapper, coord_mapper)
    stats = lifter.lift_gaf_file(input_gaf, output_gaf, unmapped_file)
    
    lifter.print_statistics()
    
    print(f"✅ Advanced lifting complete: {output_gaf}")
    
    return stats


if __name__ == "__main__":
    if len(sys.argv) < 5:
        print("Usage: python -m src.lifter.advanced_lifter <source.gfa> <target.gfa> <input.gaf> <output.gaf>")
        sys.exit(1)
    
    run_advanced_lift(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])








