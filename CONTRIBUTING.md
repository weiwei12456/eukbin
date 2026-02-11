# Contributing to EukBin

Thank you for your interest in contributing to EukBin! 🎉

This document provides guidelines for contributing to the project.

## 📋 Table of Contents

- [Getting Started](#getting-started)
- [Development Workflow](#development-workflow)
- [Code Style](#code-style)
- [Testing](#testing)
- [Documentation](#documentation)
- [Submitting Changes](#submitting-changes)

---

## 🚀 Getting Started

### 1. Fork and Clone

```bash
# Fork the repository on GitHub, then clone your fork
git clone https://github.com/YOUR_USERNAME/eukbin.git
cd eukbin

# Add upstream remote
git remote add upstream https://github.com/ORIGINAL_OWNER/eukbin.git
```

### 2. Set Up Development Environment

```bash
# Create conda environment
conda create -n eukbin-dev python=3.10
conda activate eukbin-dev

# Install dependencies
pip install -r requirements.txt

# Install in editable mode
pip install -e .

# Install development tools
pip install black flake8 mypy pytest pytest-cov pre-commit

# Set up pre-commit hooks (optional but recommended)
pre-commit install
```

### 3. Verify Installation

```bash
# Run tests
python -m pytest tests/ -v

# Check that CLI works
python -m eukbin --help
```

---

## 🔄 Development Workflow

### 1. Create a Branch

```bash
# Update your main branch
git checkout main
git pull upstream main

# Create a feature branch
git checkout -b feature/your-feature-name

# Or a bugfix branch
git checkout -b fix/bug-description
```

### 2. Make Changes

- Write clear, concise code
- Add docstrings to all functions/classes
- Update tests for your changes
- Update documentation if needed

### 3. Test Your Changes

```bash
# Run all tests
python -m pytest tests/ -v

# Run specific test file
python -m pytest tests/test_pipeline.py -v

# Run with coverage
python -m pytest tests/ --cov=eukbin --cov-report=html
```

### 4. Format Code

```bash
# Format with Black
black eukbin/ tests/

# Check style with flake8
flake8 eukbin/ tests/

# Type checking with mypy (optional)
mypy eukbin/
```

### 5. Commit Changes

```bash
git add .
git commit -m "feat: add new feature X"

# Commit message conventions:
# feat: new feature
# fix: bug fix
# docs: documentation changes
# test: test additions/changes
# refactor: code restructuring
# perf: performance improvements
```

### 6. Push and Create PR

```bash
# Push to your fork
git push origin feature/your-feature-name

# Go to GitHub and create a Pull Request
```

---

## 📝 Code Style

### Python Style Guide

We follow [PEP 8](https://www.python.org/dev/peps/pep-0008/) with some modifications:

- **Line length**: 88 characters (Black default)
- **Quotes**: Double quotes for strings
- **Imports**: Grouped by stdlib, third-party, local

### Example

```python
"""
module_name.py — Brief description

Longer description of what this module does.
"""

import logging
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from eukbin.features import EukBinExtractor

logger = logging.getLogger(__name__)


class MyClass:
    """Brief description of the class.

    Args:
        param1: Description of param1
        param2: Description of param2

    Attributes:
        attr1: Description of attr1
    """

    def __init__(self, param1: str, param2: int = 10):
        self.param1 = param1
        self.param2 = param2
        self.attr1 = self._compute_something()

    def public_method(self, x: np.ndarray) -> np.ndarray:
        """Brief description.

        Args:
            x: Input array of shape (N, D)

        Returns:
            Processed array of shape (N, K)
        """
        return self._internal_processing(x)

    def _internal_processing(self, x: np.ndarray) -> np.ndarray:
        """Private method (no docstring required for simple ones)."""
        return x * self.param2
```

### Docstring Format

Use Google-style docstrings:

```python
def function_name(arg1: str, arg2: int, optional: bool = False) -> Dict[str, int]:
    """Brief one-line description.

    Longer description if needed. Explain the purpose, algorithm,
    and any important details.

    Args:
        arg1: Description of arg1
        arg2: Description of arg2
        optional: Description of optional parameter (default: False)

    Returns:
        Dictionary mapping strings to integers

    Raises:
        ValueError: If arg2 is negative
        FileNotFoundError: If arg1 file doesn't exist

    Example:
        >>> result = function_name("test", 5)
        >>> print(result)
        {'key': 5}
    """
    if arg2 < 0:
        raise ValueError("arg2 must be non-negative")

    return {"key": arg2}
```

---

## 🧪 Testing

### Test Structure

- Place tests in `tests/` directory
- Name test files `test_*.py`
- Name test functions `test_*`
- Use descriptive test names

### Example Test

```python
"""
test_my_module.py — Tests for my_module
"""

import pytest
import numpy as np
from eukbin.my_module import MyClass


class TestMyClass:
    """Tests for MyClass."""

    def test_initialization(self):
        """Test basic initialization."""
        obj = MyClass("test", 10)
        assert obj.param1 == "test"
        assert obj.param2 == 10

    def test_public_method_shape(self):
        """Test output shape of public_method."""
        obj = MyClass("test", 10)
        x = np.random.randn(5, 3)
        result = obj.public_method(x)
        assert result.shape == (5, 3)

    def test_public_method_values(self):
        """Test output values of public_method."""
        obj = MyClass("test", 2)
        x = np.array([[1, 2, 3]])
        result = obj.public_method(x)
        expected = np.array([[2, 4, 6]])
        np.testing.assert_array_equal(result, expected)

    def test_invalid_input(self):
        """Test error handling for invalid input."""
        with pytest.raises(ValueError):
            MyClass("test", -1)
```

### Running Tests

```bash
# All tests
pytest tests/ -v

# Specific module
pytest tests/test_pipeline.py -v

# Specific test
pytest tests/test_pipeline.py::TestPipelineBasic::test_minimal_run -v

# With coverage
pytest tests/ --cov=eukbin --cov-report=term-missing

# Stop on first failure
pytest tests/ -x

# Show print statements
pytest tests/ -s
```

---

## 📚 Documentation

### Updating README

If your change affects user-facing features:

1. Update relevant sections in `README.md`
2. Add examples if introducing new functionality
3. Update FAQ if resolving common issues

### Adding New Features

When adding a new module/feature:

1. Add docstrings to all public functions/classes
2. Update `eukbin/__init__.py` to export new symbols
3. Add usage examples in README
4. Add tests with >80% coverage
5. Update `CHANGELOG.md`

---

## 📤 Submitting Changes

### Pull Request Checklist

Before submitting a PR, ensure:

- [ ] All tests pass (`pytest tests/ -v`)
- [ ] Code is formatted (`black eukbin/ tests/`)
- [ ] No style violations (`flake8 eukbin/ tests/`)
- [ ] Docstrings are added/updated
- [ ] Tests are added for new features
- [ ] README is updated if needed
- [ ] CHANGELOG.md is updated

### PR Description Template

```markdown
## Description

Brief description of the changes.

## Type of Change

- [ ] Bug fix (non-breaking change which fixes an issue)
- [ ] New feature (non-breaking change which adds functionality)
- [ ] Breaking change (fix or feature that would cause existing functionality to not work as expected)
- [ ] Documentation update

## Testing

Describe the tests you ran to verify your changes.

## Checklist

- [ ] My code follows the style guidelines
- [ ] I have performed a self-review of my own code
- [ ] I have commented my code, particularly in hard-to-understand areas
- [ ] I have made corresponding changes to the documentation
- [ ] My changes generate no new warnings
- [ ] I have added tests that prove my fix is effective or that my feature works
- [ ] New and existing unit tests pass locally with my changes

## Related Issues

Closes #123
```

---

## 🐛 Reporting Bugs

### Bug Report Template

```markdown
## Bug Description

A clear and concise description of the bug.

## To Reproduce

Steps to reproduce the behavior:
1. Run command '...'
2. With input files '...'
3. See error

## Expected Behavior

What you expected to happen.

## Error Message

```
Paste full error message and traceback here
```

## Environment

- OS: [e.g., Ubuntu 22.04]
- Python version: [e.g., 3.10.8]
- EukBin version: [e.g., 0.1.0]
- Installation method: [pip/conda/source]

## Additional Context

Any other relevant information.
```

---

## 💡 Feature Requests

### Feature Request Template

```markdown
## Feature Description

Clear description of the proposed feature.

## Use Case

Describe the problem this feature would solve.

## Proposed Solution

How you envision this feature working.

## Alternatives Considered

Other approaches you've thought about.

## Additional Context

Any other relevant information, references, or examples.
```

---

## 🤝 Code of Conduct

### Our Pledge

We are committed to providing a welcoming and inspiring community for all.

### Our Standards

**Positive behaviors:**
- Using welcoming and inclusive language
- Being respectful of differing viewpoints
- Gracefully accepting constructive criticism
- Focusing on what is best for the community

**Unacceptable behaviors:**
- Trolling, insulting/derogatory comments
- Public or private harassment
- Publishing others' private information
- Other conduct which could reasonably be considered inappropriate

---

## 📧 Questions?

- **GitHub Issues**: For bug reports and feature requests
- **GitHub Discussions**: For general questions and discussions
- **Email**: your.email@example.com

---

Thank you for contributing to EukBin! 🙏
