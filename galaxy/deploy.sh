#!/bin/bash
#
# deploy.sh - Deploy EukBin Galaxy tools
#
# Usage:
#   ./deploy.sh test         # Test tools locally
#   ./deploy.sh install      # Install to local Galaxy
#   ./deploy.sh shed         # Upload to ToolShed
#

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

# Helper functions
info() {
    echo -e "${GREEN}[INFO]${NC} $1"
}

warn() {
    echo -e "${YELLOW}[WARN]${NC} $1"
}

error() {
    echo -e "${RED}[ERROR]${NC} $1"
    exit 1
}

# Check if planemo is installed
check_planemo() {
    if ! command -v planemo &> /dev/null; then
        error "Planemo not found. Install with: pip install planemo"
    fi
    info "Planemo version: $(planemo --version)"
}

# Test tools
test_tools() {
    info "Testing EukBin Galaxy tools..."
    check_planemo

    cd tools

    # Lint tools
    info "Linting tools..."
    planemo lint eukbin_run.xml eukbin_evaluate.xml eukbin_report.xml || warn "Linting warnings found"

    # Run tests
    info "Running tool tests..."
    planemo test eukbin_run.xml --galaxy_branch release_21.05 || error "Tests failed for eukbin_run.xml"
    planemo test eukbin_evaluate.xml --galaxy_branch release_21.05 || error "Tests failed for eukbin_evaluate.xml"
    planemo test eukbin_report.xml --galaxy_branch release_21.05 || error "Tests failed for eukbin_report.xml"

    info "All tests passed! ✓"
}

# Serve tools locally
serve_tools() {
    info "Starting local Galaxy server with EukBin tools..."
    check_planemo

    cd tools
    info "Galaxy will be available at: http://localhost:9090"
    planemo serve eukbin_run.xml eukbin_evaluate.xml eukbin_report.xml
}

# Install to local Galaxy
install_local() {
    info "Installing to local Galaxy..."

    if [ -z "$GALAXY_ROOT" ]; then
        error "GALAXY_ROOT environment variable not set"
    fi

    # Create tool directory
    TOOL_DIR="$GALAXY_ROOT/tools/eukbin"
    mkdir -p "$TOOL_DIR"

    # Copy tools
    info "Copying tools to $TOOL_DIR..."
    cp tools/*.xml "$TOOL_DIR/"
    cp -r test-data "$TOOL_DIR/"

    # Update tool_conf.xml
    info "Please add the following to $GALAXY_ROOT/config/tool_conf.xml:"
    echo ""
    cat << 'EOF'
<section id="metagenomics" name="Metagenomics">
  <tool file="eukbin/eukbin_run.xml" />
  <tool file="eukbin/eukbin_evaluate.xml" />
  <tool file="eukbin/eukbin_report.xml" />
</section>
EOF
    echo ""
    info "Then restart Galaxy: sh $GALAXY_ROOT/run.sh --restart"
}

# Upload to ToolShed
upload_shed() {
    info "Uploading to Galaxy ToolShed..."
    check_planemo

    # Check .shed.yml exists
    if [ ! -f ".shed.yml" ]; then
        error ".shed.yml not found"
    fi

    # Create tarball
    info "Creating tool tarball..."
    planemo shed_create --shed_target toolshed

    info "Tools uploaded to ToolShed!"
    info "View at: https://toolshed.g2.bx.psu.edu/"
}

# Update existing ToolShed repository
update_shed() {
    info "Updating ToolShed repository..."
    check_planemo

    planemo shed_update --check_diff --shed_target toolshed

    info "ToolShed repository updated!"
}

# Main menu
show_usage() {
    cat << EOF
EukBin Galaxy Tools Deployment Script

Usage: $0 COMMAND

Commands:
  test        Run Planemo tests on all tools
  serve       Start local Galaxy with tools
  install     Install tools to local Galaxy (\$GALAXY_ROOT)
  lint        Run linting checks
  upload      Upload tools to ToolShed (first time)
  update      Update existing ToolShed repository
  help        Show this help message

Examples:
  # Test tools before deployment
  $0 test

  # Try tools in local Galaxy instance
  $0 serve

  # Install to production Galaxy
  export GALAXY_ROOT=/path/to/galaxy
  $0 install

  # Upload to ToolShed
  $0 upload

Environment Variables:
  GALAXY_ROOT     Path to Galaxy installation (for 'install' command)

EOF
}

# Main logic
case "${1:-}" in
    test)
        test_tools
        ;;
    serve)
        serve_tools
        ;;
    install)
        install_local
        ;;
    lint)
        check_planemo
        cd tools
        planemo lint eukbin_run.xml eukbin_evaluate.xml eukbin_report.xml
        ;;
    upload)
        upload_shed
        ;;
    update)
        update_shed
        ;;
    help|--help|-h)
        show_usage
        ;;
    *)
        error "Unknown command: ${1:-}\n"
        show_usage
        exit 1
        ;;
esac
