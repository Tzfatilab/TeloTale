"""Shared presentation tokens; numerical data and plot scales are unaffected."""
from functools import lru_cache
import json
from telotale.infrastructure.resources import package_root, resource_root


@lru_cache(maxsize=1)
def design_tokens():
    return json.loads((resource_root() / 'design.json').read_text(encoding='utf-8'))


def interface_color(role):
    return design_tokens()['interface'][role]


def qt_style(template):
    """Resolve semantic interface colors after normal Python string formatting."""
    for role, value in design_tokens()['interface'].items():
        template = template.replace('@'+role+'@', value)
    return template


@lru_cache(maxsize=1)
def scientific_theme():
    """Read the existing biological palette through the shared design registry."""
    return json.loads((package_root() / design_tokens()['scientific_theme']).read_text(encoding='utf-8'))
