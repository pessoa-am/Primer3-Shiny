# Copyright 2023 Alberto Pessoa <pessoa.am@gmail.com>
#
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU Affero General Public License as published by
# the Free Software Foundation; either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# # You should have received a copy of the
# GNU Affero General Public License along with this program.
# If not, see <https://www.gnu.org/licenses/>.


import sys
sys.path.append('..')

from shiny import App, ui
from primer3_sh_help import sh_help

help_content = [
    ui.h1("Primer3 - Help", class_="header-title"),
    ui.p(ui.a("← Back to Home", href="/")),
]

for section_key, section_content in sh_help.items():
    help_content.append(
        ui.div(
            ui.markdown(section_content),
            id=section_key,
        )
    )

app_ui = ui.page_fluid(
    ui.head_content(
        ui.tags.script("""
            window.MathJax = {
              tex: {
                inlineMath: [['$', '$'], ['\\\\(', '\\\\)']],
                displayMath: [['$$', '$$'], ['\\\\[', '\\\\]']]
              },
              svg: { fontCache: 'global' }
            };
        """),
        ui.tags.script(
            id="MathJax-script",
            async_=True,
            src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js"
        ),
        ui.tags.style("""
            .header-title { font-size: 2.5em; font-weight: bold; margin-bottom: 0.5em; }
            .container-fluid { max-width: 1200px; margin: 0 auto; padding: 0 1rem; }
            @media (max-width: 1200px) { .container-fluid { max-width: 100%; } }
            .header-subtitle { font-size: 1.1em; color: #666; margin-bottom: 1em; }
            h2 { border-bottom: 1px solid #ddd; padding-bottom: 0.5em; margin-top: 1.5em; }
        """)
    ),
    *help_content,
)

app = App(app_ui, server=None)