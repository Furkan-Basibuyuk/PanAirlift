#!/usr/bin/env python3
"""
Format Detector - Alignment format detection
Supports: BAM, SAM, GAF, GAM
"""

import os


def detect_format(filepath):
    """
    Detect alignment file format
    
    Args:
        filepath: Path to alignment file
        
    Returns:
        str: 'BAM', 'SAM', 'GAF', 'GAM', or 'UNKNOWN'
    """
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"File not found: {filepath}")
    
    # Check extension first
    ext = filepath.lower()
    if ext.endswith('.bam'):
        return 'BAM' if _is_bam(filepath) else 'UNKNOWN'
    elif ext.endswith('.sam'):
        return 'SAM' if _is_sam(filepath) else 'UNKNOWN'
    elif ext.endswith('.gaf'):
        return 'GAF' if _is_gaf(filepath) else 'UNKNOWN'
    elif ext.endswith('.gam'):
        return 'GAM'
    
    # Try content-based detection
    if _is_bam(filepath):
        return 'BAM'
    elif _is_sam(filepath):
        return 'SAM'
    elif _is_gaf(filepath):
        return 'GAF'
    
    return 'UNKNOWN'


def _is_bam(filepath):
    """Check if file is BAM (gzip magic bytes)"""
    try:
        with open(filepath, 'rb') as f:
            magic = f.read(2)
            return magic == b'\x1f\x8b'
    except:
        return False


def _is_sam(filepath):
    """Check if file is SAM (text with @ headers or 11 fields)"""
    try:
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith('@'):
                    return True
                # SAM alignment line has at least 11 fields
                fields = line.split('\t')
                return len(fields) >= 11
        return False
    except:
        return False


def _is_gaf(filepath):
    """Check if file is GAF (12+ tab-separated fields)"""
    try:
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                # GAF has at least 12 required fields
                fields = line.split('\t')
                return len(fields) >= 12
        return False
    except:
        return False


def get_format_info(format_type):
    """Get information about format"""
    info = {
        'BAM': {
            'name': 'Binary Alignment/Map',
            'type': 'binary',
            'reference': 'linear',
            'extension': '.bam'
        },
        'SAM': {
            'name': 'Sequence Alignment/Map',
            'type': 'text',
            'reference': 'linear',
            'extension': '.sam'
        },
        'GAF': {
            'name': 'Graph Alignment Format',
            'type': 'text',
            'reference': 'graph',
            'extension': '.gaf'
        },
        'GAM': {
            'name': 'Graph Alignment/Map',
            'type': 'binary',
            'reference': 'graph',
            'extension': '.gam'
        }
    }
    return info.get(format_type, None)


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) < 2:
        print("Usage: format_detector.py <alignment_file>")
        sys.exit(1)
    
    filepath = sys.argv[1]
    fmt = detect_format(filepath)
    info = get_format_info(fmt)
    
    print(f"File: {filepath}")
    print(f"Format: {fmt}")
    if info:
        print(f"Name: {info['name']}")
        print(f"Type: {info['type']}")
        print(f"Reference: {info['reference']}")








