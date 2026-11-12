"""HTML Dashboard Generators for GroupSim Analysis

This module provides functional utilities for generating HTML dashboards
from GroupSim analysis results. All functions are pure and stateless.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import pandas as pd


# =============================================================================
# File I/O Helper Functions
# =============================================================================

def get_templates_dir() -> Path:
    """Get the default templates directory path."""
    return Path(__file__).parent / "templates"


def read_template(template_name: str, templates_dir: Path = None) -> str:
    """Read HTML template file from templates directory.
    
    Args:
        template_name: Name of the template file
        templates_dir: Optional custom templates directory path
        
    Returns:
        Template content as string
    """
    if templates_dir is None:
        templates_dir = get_templates_dir()
    
    template_path = templates_dir / template_name
    with open(template_path, 'r', encoding='utf-8') as f:
        return f.read()


def write_html(content: str, output_path: Path) -> Path:
    """Write HTML content to file, creating parent directories if needed.
    
    Args:
        content: HTML content to write
        output_path: Path where HTML file will be saved
        
    Returns:
        Path to the written file
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write(content)
    return output_path


# =============================================================================
# Navigation Dashboard Generation
# =============================================================================

def generate_navigation(output_path: Path, pages: Dict[str, str]) -> Path:
    """Generate navigation HTML with tabs for multiple dashboards.
    
    Args:
        output_path: Where to save the navigation HTML
        pages: Dict mapping page keys to filenames (e.g., {"1d_analysis": "dashboard.html"})
    
    Returns:
        Path to generated navigation file
    """
    template = read_template("navigation.html")
    
    tabs = []
    contents = []
    
    for idx, (label, filename) in enumerate(pages.items()):
        # Format label: "1d_analysis" -> "1D Analysis"
        display_label = label.replace("_", " ").title()
        
        # First tab is active by default
        is_active = idx == 0
        active_class = " active" if is_active else ""
        src_attr = f' src="{filename}"' if is_active else ""
        
        # Generate tab button
        tabs.append(
            f'<button class="tab-button{active_class}" '
            f'data-tab="tab{idx}">{display_label}</button>'
        )
        
        # Generate tab content
        contents.append(
            f'<div id="tab{idx}" class="tab-content{active_class}" '
            f'data-src="{filename}"><iframe{src_attr}></iframe></div>'
        )
    
    # Replace placeholders in template
    html = template.replace('{TAB_BUTTONS}', ''.join(tabs))
    html = html.replace('{TAB_CONTENTS}', ''.join(contents))
    
    return write_html(html, output_path)


# =============================================================================
# 1D Analysis Dashboard Generation
# =============================================================================

def generate_groupsim_1d_dashboard(
    results_df: pd.DataFrame,
    group_names: List[str],
    fasta_content: str,
    output_path: Path
) -> Path:
    """Generate 1D single-position analysis dashboard.
    
    Args:
        results_df: DataFrame with 1D analysis results
        group_names: List of group names
        fasta_content: FASTA file content
        output_path: Where to save the dashboard HTML
        
    Returns:
        Path to generated dashboard file
    """
    template = read_template("groupsim_1d.html")
    
    # Convert data to JSON
    results_json = results_df.to_json(orient="records")
    group_names_json = json.dumps(group_names)
    
    # Replace placeholders
    html = template.replace('{RESULTS_JSON}', results_json)
    html = html.replace('{GROUP_NAMES_JSON}', group_names_json)
    
    return write_html(html, output_path)


# =============================================================================
# 2D Analysis Dashboard Generation
# =============================================================================

def generate_groupsim_2d_dashboard(
    csv_path: Path,
    fasta_content: str,
    output_path: Path
) -> Path:
    """Generate 2D position-pair analysis dashboard.
    
    Args:
        csv_path: Path to CSV file with 2D results (already processed)
        fasta_content: FASTA alignment content for AA distribution visualization
        output_path: Where to save the dashboard HTML
        
    Returns:
        Path to generated dashboard file
    """
    # Read the already-processed CSV file
    with open(csv_path, 'r', encoding='utf-8') as f:
        csv_content = f.read()
    
    # Read templates
    template = read_template("groupsim_2d.html")
    popup_template = read_template("pair_matrix_popup.html")
    
    # Embed CSV data, FASTA content, and popup template in JavaScript
    csv_escaped = json.dumps(csv_content)
    fasta_escaped = json.dumps(fasta_content)
    popup_escaped = json.dumps(popup_template)
    
    html = template.replace(
        'const CSV_DATA = null;',
        f'const CSV_DATA = {csv_escaped};'
    )
    html = html.replace(
        'const FASTA_CONTENT = null;',
        f'const FASTA_CONTENT = {fasta_escaped};'
    )
    html = html.replace(
        'const POPUP_TEMPLATE = null;',
        f'const POPUP_TEMPLATE = {popup_escaped};'
    )
    
    return write_html(html, output_path)
