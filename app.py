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

from shiny import App, reactive, render, ui, module
from shiny.types import SilentException
from primer3.bindings import design_primers
from primer3_sh_args import (
    example_values, task_help, primer_task, table_th, table_salt,
    sh_args, sh_default_values, sh_static_values, example_values
)

from primer3_sh_help import sh_help
from starlette.applications import Starlette
from starlette.routing import Mount, Route
from starlette.responses import RedirectResponse
from pages.help import app as help_app
from pages.about import app as about_app
import misprime_libs
import json

colors = {'LEFT': '#8383FC', 'INTERNAL': '#DE83FC', 'RIGHT': '#FCFC83', 'EXCLUDED_REGION': '#FB6A6A', 'TARGET': '#0DF20D', 'INCLUDED_REGION': '#83FCFC'}

def text_monospace(text):
    """Wrap text in monospace font span."""
    return f'<span style="font-family: monospace, \'Courier New\';">{text}</span>'


def highlight(text, color):
    """Wrap text in colored background span."""
    return f'<span style="color:black; background-color: {color}">{text}</span>'


def label_tooltip(key, label=None):
    """
    Create a UI label with tooltip based on sh_args entry.
    Displays a question circle icon next to the label with help text on hover.
    """
    if key not in sh_args:
        return key
    
    arg_info = sh_args[key]

    if label is None:
        label = arg_info.get('label', key)

    help = arg_info.get('help', '')
    
    if help:
        return ui.tooltip(
            ui.markdown(f"{label} <sup>**?**</sup>"),
            help,
            placement="right",
            id=f"{key}_tooltip"
        )
    else:
        return ui.markdown(label)

def hierarchize(primer3_results):
    results = {}
    p = 0
    results['PRIMERS'] = []
    results['EXPLAIN'] = {}
    for k, v in primer3_results.items():
        if k.startswith('PRIMER_'):
            tmp = k.split('_', 3)
            if len(tmp) == 2:
                results[tmp[1]] = v
                continue
            if tmp[2] == 'EXPLAIN':
                results['EXPLAIN'][tmp[0] + '_' + tmp[1]] = v
            elif tmp[2].isdigit():
                p = int(tmp[2])
                while p + 1 > len(results['PRIMERS']):
                    results['PRIMERS'].append({})
                if tmp[1] not in results['PRIMERS'][p]:
                    results['PRIMERS'][p][tmp[1]] = {}
                if len(tmp) > 3:
                    results['PRIMERS'][p][tmp[1]][tmp[3]] = v
                else:
                    results['PRIMERS'][p][tmp[1]]['POSITION'] = v[0]
                    results['PRIMERS'][p][tmp[1]]['LENGTH'] = v[1]
            elif tmp[2] == 'NUM':
                pass
        else:
            results[k] = v
    return results


def sequence_block(seq, LEFT_POSITION=None, LEFT_LENGTH=None, INTERNAL_POSITION=None, INTERNAL_LENGTH=None, RIGHT_POSITION=None, RIGHT_LENGTH=None, EXCLUDED_REGION=None, TARGET=None, INCLUDED_REGION=None):
    def non_intersecting_parts(ranges, ref):
        non_intersecting = []
        label, start, end = ref
        for _, r_start, r_end in ranges:
            if r_end >= start and r_start <= end:
                if r_start > start:
                    non_intersecting.append((label, start, r_start - 1))
                start = r_end + 1
        if end >= start:
            non_intersecting.append((label, start, end))
        return non_intersecting

    def remove_overlap(ranges):
        ranges.sort(key=lambda x: x[1])
        merged = [ranges[0]]
        for current in ranges[1:]:
            previous = merged[-1]
            if current[1] <= previous[2]:
                merged[-1] = (previous[0], previous[1], max(previous[2], current[2]))
            else:
                merged.append(current)
        return merged

    ranges = []
    io_range = None
    p_ranges = []
    e_ranges = []
    t_ranges = []
    range_gaps = []
    block_coords = []
    ir_start = len(seq) + 1
    ir_end = 0
    if LEFT_POSITION is not None and LEFT_LENGTH is not None:
        p_ranges.append(('LEFT', LEFT_POSITION, LEFT_POSITION + LEFT_LENGTH - 1))
    if INTERNAL_POSITION is not None and INTERNAL_LENGTH is not None:
        io_range = ('INTERNAL', INTERNAL_POSITION, INTERNAL_POSITION + INTERNAL_LENGTH - 1)
    if RIGHT_POSITION is not None and RIGHT_LENGTH is not None:
        p_ranges.append(('RIGHT', RIGHT_POSITION - RIGHT_LENGTH + 1, RIGHT_POSITION))

    if EXCLUDED_REGION is not None:
        for start, length in EXCLUDED_REGION:
            e_ranges.append(('EXCLUDED_REGION', start - 1, start + length - 2))
        e_ranges = remove_overlap(e_ranges)
        ranges += e_ranges

    if TARGET is not None:
        for start, length in TARGET:
            t_ranges.append(('TARGET', start - 1, start + length - 2))
        t_ranges = remove_overlap(t_ranges)
        ranges += t_ranges
        if io_range is not None:
            p_ranges += non_intersecting_parts(t_ranges, io_range)
    elif io_range is not None:
        p_ranges.append(io_range)

    if EXCLUDED_REGION is not None or TARGET is not None:
        range_gaps = remove_overlap(e_ranges + t_ranges)

    for p_range in p_ranges:
        if len(range_gaps) > 0:
            ranges += non_intersecting_parts(range_gaps, p_range)
        else:
            ranges += [p_range]

    if INCLUDED_REGION is not None:
        i_range = ''
        for start, length in INCLUDED_REGION:
            ir_start = start - 1
            ir_end = start + length - 2
            i_range = ('INCLUDED_REGION', ir_start, ir_end)
            break
        range_gaps = remove_overlap(ranges)
        ranges += non_intersecting_parts(range_gaps, i_range)

    for label, start, end in ranges:
        start_line = start // 50
        end_line = end // 50
        if start_line == end_line:
            block_coords.append((label, start, end))
        else:
            block_coords.append((label, start, (start_line + 1) * 50 - 1))
            for i in range(start_line + 1, end_line):
                block_coords.append((label, i * 50, (i + 1) * 50 - 1))
            block_coords.append((label, end_line * 50, end))
    formatted_seq = ''
    c = 0
    close = False
    block_coords = sorted(block_coords, key=lambda x: x[1])

    for i, char in enumerate(seq):
        if c < len(block_coords):
            label, block_start, block_end = block_coords[c]
            if i % 50 == 0:
                formatted_seq += str(i + 1)
                padding = 0
                while padding < 12 - len(str(i + 1)):
                    formatted_seq += "&nbsp;"
                    padding += 1
            if i == block_start:
                formatted_seq += f'<span style="color:black; background-color: {colors[label]}">'
                close = True
            if (i + 1) % 10 == 0 and (i + 1) % 50 != 0:
                formatted_seq += char
                if io_range is not None:
                    io_start = io_range[1]
                    io_end = io_range[2]
                else:
                    io_start = len(seq) + 1
                    io_end = 0
                if i == block_end and io_start < i <= io_end and label == 'TARGET':
                    formatted_seq += '</span><span style="color:black; background-color: ' + colors['INTERNAL'] + '">'
                elif i > 0 and i == ir_end and label == 'INCLUDED_REGION':
                    formatted_seq += '</span><span>'
                elif i == block_end and ir_start < i < ir_end and label != 'INCLUDED_REGION':
                    formatted_seq += '</span><span style="color:black; background-color: ' + colors['INCLUDED_REGION'] + '">'
                elif i == block_end and ir_start >= i >= ir_end:
                    formatted_seq += '</span><span>'
                formatted_seq += '&nbsp;&nbsp;'
            elif (i + 1) % 50 == 0:
                formatted_seq += f'{char}<br>\n'
            else:
                formatted_seq += char
            if i == block_end and close:
                formatted_seq += "</span>"
                c += 1
                close = False
        else:
            if i % 50 == 0:
                formatted_seq += str(i + 1)
                padding = 0
                while padding < 12 - len(str(i + 1)):
                    formatted_seq += "&nbsp;"
                    padding += 1
            if (i + 1) % 10 == 0 and (i + 1) % 50 != 0:
                formatted_seq += f'{char}&nbsp;&nbsp;'
            elif (i + 1) % 50 == 0:
                formatted_seq += f'{char}<br>\n'
            else:
                formatted_seq += char
    return f'<span style="font-family: monospace, \'Courier New\';">{formatted_seq}</span>'


def ranges_to_list(input):
    r_list = input.split()
    output = []
    for s in r_list:
        if ',' in s:
            rs = s.split(',')
        elif '-' in s:
            rs = s.split('-')
        output.append([int(x) for x in rs])
    return output

def reset_values():
    """Reset all parameter values to defaults"""
    return {key: dict(sh_default_values[key]) for key in sh_default_values}

def get_task_region_flags(task):
    """Get boolean flags for which regions apply to current task. Avoids repeated conditions."""
    return {
        "show_excluded": task in ["Detection", "Primer_List"],
        "show_target": task in ["Detection", "Sequencing"],
        "show_included": task in ["Detection", "Cloning", "Primer_List"],
    }



app_ui = ui.page_fluid(
    ui.tags.head(
        ui.tags.base(target="_blank"),
        ui.tags.style("""
            /* force vertical scrollbar */
            body { overflow-y: scroll; }
            /* Centered layout (similar to Streamlit's layout="centered") */
            .container-fluid { max-width: 1200px; margin: 0 auto; padding: 0 1rem; }
            @media (max-width: 1200px) { .container-fluid { max-width: 100%; } }
            .header-title { font-size: 2.5em; font-weight: bold; margin-bottom: 0.5em; }
            .header-subtitle { font-size: 1.1em; color: #666; margin-bottom: 1em; }
            .tab-content { padding: 1.5em 0; }
            .input-section { background-color: #f8f9fa; padding: 1em; border-radius: 0.25em; margin-bottom: 1em; }
            .help-link { color: #0066cc; text-decoration: none; }
            .help-link:hover { text-decoration: underline; }
            .nav-underline .nav-link,.nav-underline .nav-tabs>li>a,.nav-underline .nav-pills>li>a,.nav-underline :where(ul.nav.navbar-nav > li)>a {
            border-bottom: transparent; }
        """)
    ),
    
    ui.output_ui("view_container_ui"),
        class_="page-container"
)



def server(input, output, session):

    input_ids = list(sh_default_values.keys())

    params = reactive.Value({})
    show_results = reactive.Value(False)
    current_task = reactive.Value("Detection")
    results_data = reactive.Value(None)
    form_state = reactive.Value({})

    sh_values = reactive.Value(reset_values())

    def capture_form_state():
        """Capture all form input values"""
        state = {}
        for field_id in input_ids:
            input_func = getattr(input, field_id, None)
            if input_func and callable(input_func):
                try:
                    state[field_id] = input_func()
                except SilentException:
                    pass
        return state

    def restore_form_state(state):
        """Restore all form input values from state dict"""
        for key, value in state.items():
            session.send_input_message(key, {"value": value})

    @reactive.Effect
    def _():
        current_task.set(input.task())

    @reactive.Effect
    @reactive.event(input.load_example)
    def _():
        for key, value in example_values.items():
            try:
                session.send_input_message(key, {"value": value})
            except Exception:
                pass

    @reactive.Effect
    @reactive.event(input.reset_form)
    def _():
        for field_id in input_ids:
            try:
                if field_id in sh_default_values:
                    default_val = sh_default_values[field_id].get("value", "")
                else:
                    default_val = ""
                session.send_input_message(field_id, {"value": default_val})
            except Exception:
                pass

        show_results.set(False)
        results_data.set(None)
        sh_values.set(reset_values())
        params.set({})
        form_state.set({})

    @reactive.Effect
    @reactive.event(input.back_to_input)
    def _():
        show_results.set(False)
        restore_form_state(form_state.get())

    @output
    @render.ui
    def view_container_ui():
        """Show form when input mode, show results when results ready"""
        show = show_results.get()
        
        if show:
            return ui.div(
                ui.output_ui("results_ui"),
                id="results_container",
                style="margin-top: 2em;"
            )
        else:
            return ui.div(
                ui.h1("Primer3", class_="header-title"),
                ui.navset_underline(
                    ui.nav("Pick primers from a DNA sequence",
                        ui.row(
                            ui.column(
                                3,
                                ui.input_selectize(
                                    "task",
                                    "Task",
                                    choices=("Detection", "Cloning", "Sequencing", "Primer_List", "Primer_Check"),
                                    selected="Detection"
                                )
                            ),
                            ui.column(
                                3,
                                ui.div(
                                    {"class": "form-group shiny-input-container"},
                                    
                                    ui.tags.label(
                                        ui.tooltip(ui.span("Settings preset ", ui.tags.sup(ui.strong("?"))), "Not implemented yet"),
                                        **{"class": "control-label"}
                                    ),
                                    ui.div(
                                            {"class": "selectize-input"},
                                            ui.div(
                                                {"class": "item"},
                                                ui.span("Default", {"style": "color: #838383;"})
                                            )
                                        )
                                )
                                # ui.input_selectize(
                                #     "settings_preset",
                                #     "Settings preset",
                                #     choices=("Default", "qPCR", "Probe"),
                                #     selected="Default",
                                # )
                            ),
                            ui.column(6,
                                      ui.row(
                                            ui.column(12, ui.div(style="height: 1em;"))
                                      ),
                            ui.row(
                            ui.column(2),
                            ui.column(
                                5,
                                ui.input_action_button("reset_form", "Reset form", class_="btn-secondary"),
                            ),
                            ui.column(
                                5,
                                ui.input_action_button("pick_primers", "Pick Primers", class_="btn-primary")
                            )))
                        ),
                    ),
                    ui.nav_spacer(),
                    ui.nav_control(ui.a("About", href="/About", class_="help-link")),
                    ui.nav_control(ui.a("Help", href="/Help", class_="help-link")),
                ),
                ui.navset_card_tab(
                    ui.nav(
                        "Main",
                        ui.div(
                            ui.row(
                                ui.column(4,
                                    ui.input_action_button("load_example", "Load Example", class_="btn-secondary", width="100%"),
                                    ui.div(style="margin-top: 0.5em;"),
                                    ui.input_text(
                                        "SCRIPT_SEQUENCE_ID",
                                        label_tooltip("SCRIPT_SEQUENCE_ID"),
                                        value="",
                                    )
                                ),
                                ui.column(5),
                                ui.column(
                                    3,
                                    ui.row(
                                        ui.column(11,
                                            ui.input_action_button(
                                                "sequence_file",
                                                "Upload a sequence file",
                                                disabled=True,
                                                width="100%"
                                            )
                                            ),
                                    ui.column(1,
                                    ui.tooltip(ui.HTML("<sup><strong>?</strong></sup>"), "Not implemented yet"))
                                    )
                                )
                            ),
                            ui.output_ui("main_content_ui"),
                            class_="tab-content"
                        )
                    ),
                    ui.nav(
                        "General Settings",
                        ui.div(
                            ui.output_ui("general_settings_ui"),
                            class_="tab-content"
                        )
                    ),
                    ui.nav(
                        "Advanced Settings",
                        ui.div(
                            ui.output_ui("advanced_settings_ui"),
                            class_="tab-content"
                        )
                    ),
                    ui.nav(
                        "Penalty Weights",
                        ui.div(
                            ui.output_ui("penalty_weights_ui"),
                            class_="tab-content"
                        )
                    ),
                    ui.nav(
                        "Internal Oligo",
                        ui.div(
                            ui.output_ui("internal_oligo_ui"),
                            class_="tab-content"
                        )
                    ),
                    ui.nav(
                        "Sequence Quality",
                        ui.div(
                            ui.output_ui("sequence_quality_ui"),
                            class_="tab-content"
                        )
                    ),
                ),
            )
    
    @output
    @render.ui
    def results_ui():

        primer_type = {'LEFT': 'Left Primer',
                    'INTERNAL': 'Internal Oligo',
                    'RIGHT': 'Right Primer'
                    }

        show = show_results.get()
        results_dict = results_data.get()

        if not show or results_dict is None:
            return ui.div()

        params = results_dict.get("params", {})

        if "error" in results_dict:
            error_content = [
                ui.tags.h2("Error", class_="header-title"),
                ui.markdown(f"```\n{results_dict['error']}\n```"),
                ui.tags.details(
                    ui.tags.summary("Traceback"),
                    ui.markdown(f"```\n{results_dict.get('traceback','')}\n```")
                ),
            ]
            error_content.append(
                ui.tags.details(
                    ui.tags.summary("View input parameters (JSON)"),
                    ui.markdown(f"```json\n{json.dumps({k: v for k, v in params.items() if not k.startswith('SCRIPT_')}, indent=2)}\n```"),
                    open=False
                )
            )
            error_content.append(
                ui.tags.details(
                    ui.tags.summary("View parameters sent to primer3 (JSON)"),
                    ui.markdown(f"```json\n{json.dumps({'seq_args': results_dict.get('seq_args', {}), 'global_args': results_dict.get('global_args', {})}, indent=2)}\n```"),
                    open=True
                )
            )
            error_content.append(ui.input_action_button("back_to_input", "Back"))
            return ui.div(*error_content)

        results = results_dict["results"]
        seq_args = results_dict.get("seq_args", {})
        sequence_block_params = {'seq': params["SEQUENCE_TEMPLATE"]}
        for region in ['SEQUENCE_EXCLUDED_REGION', 'SEQUENCE_TARGET', 'SEQUENCE_INCLUDED_REGION']:
            bp = region.replace('SEQUENCE_', '')
            if region in seq_args:
                sequence_block_params[bp] = seq_args[region]

        content = [
            ui.tags.h2("Primer3 Results", class_="header-title"),
            ui.input_action_button("back_to_input", "Back"),
        ]
        
        primers = results.get("PRIMERS", [])
        
        if not primers:
            content.append(ui.markdown("**No primers designed.** Check parameters or sequence."))
        else:
            content.append(ui.markdown(f"**Found {len(primers)} primer pair(s)**"))
            content.append(ui.markdown("---"))
            
            for p, primer in enumerate(primers):
                primer_number = params['SCRIPT_PRIMER_NAME_ACRONYM_SPACER']
                if p > 0:
                    primer_number = f'{primer_number}{p+1}{primer_number}'
                if "PAIR" in primer:
                    content.append(ui.markdown(f"### Pair: {p + 1}"))
                
                for pt in primer_type:
                    if pt in primer:
                        sequence_block_params[f'{pt}_POSITION'] = primer[pt]['POSITION']
                        sequence_block_params[f'{pt}_LENGTH'] = primer[pt]['LENGTH']
                        
                        type_names = {'LEFT': 'Left Primer', 'INTERNAL': 'Internal Oligo', 'RIGHT': 'Right Primer'}
                        acronym_keys = {'LEFT': 'SCRIPT_PRIMER_NAME_ACRONYM_LEFT', 'INTERNAL': 'SCRIPT_PRIMER_NAME_ACRONYM_INTERNAL', 'RIGHT': 'SCRIPT_PRIMER_NAME_ACRONYM_RIGHT'}
                        
                        color = colors.get(pt, '#888888')
                        type_name = type_names.get(pt, pt)
                        
                        pos = primer[pt].get("POSITION", "—")
                        length = primer[pt].get("LENGTH", "—")
                        seq = primer[pt].get("SEQUENCE", "—")
                        primer_name = f"{params.get('SCRIPT_SEQUENCE_ID', '')}{params.get('SCRIPT_PRIMER_NAME_ACRONYM_SPACER', '')}{p + 1}"
                        primer_name += params.get(acronym_keys.get(pt, ''), '')
                        
                        header_html = f'<div style="margin: 0.5em 0;">{highlight(f"{type_name} {p + 1}: {primer_name}", color)}&nbsp;&nbsp;Sequence: {text_monospace(seq)}</div>'
                        stats_html = f'<div style="margin: 0.5em 0; font-size: 0.9em;">Start: {pos} | Length: {length} | Tm: {primer[pt].get("TM", "—")} | CG: {primer[pt].get("GC_PERCENT", "—")} | ANY: {primer[pt].get("SELF_ANY", "—")} | SELF: {primer[pt].get("SELF_END", "—")}</div>'
                        
                        content.append(ui.HTML(header_html))
                        content.append(ui.HTML(stats_html))

                        if 'LIBRARY_MISPRIMING' in primer[pt]:
                            content.append(ui.markdown(f"**Mispriming:** {primer[pt]['LIBRARY_MISPRIMING'][0]:.2f}, {primer[pt]['LIBRARY_MISPRIMING'][1]}"))

                
                if "PAIR" in primer:
                    pair = primer["PAIR"]
                    pair_html = '<div style="display: grid; grid-template-columns: repeat(3, 1fr); gap: 1em; margin: 1em 0; padding: 0.5em; background: #f5f5f5; border-radius: 0.25em;">'
                    pair_html += f'<div><strong>Product Size:</strong> {pair.get("PRODUCT_SIZE", "—")}</div>'
                    pair_html += f'<div><strong>Pair Any:</strong> {pair.get("COMPL_ANY", "—")}</div>'
                    pair_html += f'<div><strong>Pair End:</strong> {pair.get("COMPL_END", "—")}</div>'
                    pair_html += '</div>'
                    content.append(ui.HTML(pair_html))
                
                if "SEQUENCE_EXCLUDED_REGION" in seq_args:
                    for idx_region, (start, length) in enumerate(seq_args["SEQUENCE_EXCLUDED_REGION"]):
                        region_num = "" if len(seq_args["SEQUENCE_EXCLUDED_REGION"]) == 1 else f" {idx_region + 1}"
                        content.append(ui.HTML(f'<div style="margin: 0.25em 0;"><span style="color:black; background-color: #FB6A6A; padding: 0.2em 0.5em; border-radius: 0.2em;">Excluded region{region_num}:</span> <small>Start: {start}; Length: {length}</small></div>'))
                
                if "SEQUENCE_TARGET" in seq_args:
                    for idx_region, (start, length) in enumerate(seq_args["SEQUENCE_TARGET"]):
                        region_num = "" if len(seq_args["SEQUENCE_TARGET"]) == 1 else f" {idx_region + 1}"
                        target = seq_args["SEQUENCE_TARGET"]
                        content.append(ui.HTML(f'<div style="margin: 0.25em 0;"><span style="color:black; background-color: #0DF20D; padding: 0.2em 0.5em; border-radius: 0.2em;">Target{region_num}:</span> <small>Start: {start}; Length: {length}</small></div>'))
                
                if "SEQUENCE_INCLUDED_REGION" in seq_args:
                    for idx_region, (start, length) in enumerate(seq_args["SEQUENCE_INCLUDED_REGION"]):
                        region_num = "" if len(seq_args["SEQUENCE_INCLUDED_REGION"]) == 1 else f" {idx_region + 1}"
                        included_region = seq_args["SEQUENCE_INCLUDED_REGION"]
                        content.append(ui.HTML(f'<div style="margin: 0.25em 0;"><span style="color:black; background-color: #83FCFC; padding: 0.2em 0.5em; border-radius: 0.2em;">Included region{region_num}:</span> <small>Start: {start}; Length: {length}</small></div>'))
                
                should_show = False
                
                if "PAIR" in primer:
                    if p == 0:
                        should_show = True
                    else:
                        should_show = params.get("SCRIPT_SEQUENCE_BLOCK_FIRST", True)
                else:
                    show_singles = not params.get("SCRIPT_SEQUENCE_BLOCK_PAIRS", True)
                    if show_singles:
                        if p == 0:
                            should_show = True
                        else:
                            should_show = params.get("SCRIPT_SEQUENCE_BLOCK_FIRST", True)
                
                if should_show:
                    
                    try:
                        seq_viz = sequence_block(
                            **sequence_block_params
                        )
                        content.append(ui.HTML(f"<div style='margin: 1em 0; padding: 1em; background-color: #f5f5f5; border-radius: 0.25em; overflow-x: auto;'>{seq_viz}</div>"))
                    except Exception as e:
                        pass
                
                content.append(ui.markdown("---"))
        
        content.append(ui.markdown("### Statistics"))
        for primer_type, explain in results['EXPLAIN'].items():
            if primer_type == 'PRIMER_LEFT':
                content.append(ui.markdown(f"**Left Primer:** {explain}"))
            if primer_type == 'PRIMER_INTERNAL':
                content.append(ui.markdown(f"**Internal Oligo:** {explain}"))
            if primer_type == 'PRIMER_RIGHT':
                content.append(ui.markdown(f"**Right Primer:** {explain}"))
            if primer_type == 'PRIMER_PAIR':
                content.append(ui.markdown(f"**Primer Pairs:** {explain}"))
        content.append(ui.markdown("---"))        

        if params["SCRIPT_SHOW_INPUT"]:
            seq_args_result = results_dict.get("seq_args", {})
            global_args_result = results_dict.get("global_args", {})
            p3_args = []
            
            for key, value in seq_args_result.items():
                if key in ["SEQUENCE_EXCLUDED_REGION", "SEQUENCE_TARGET", "SEQUENCE_INCLUDED_REGION"]:
                    if isinstance(value, list) and value:
                        range_strs = [f"{r[0]},{r[1]}" for r in value]
                        p3_args.append(f'{key}={" ".join(range_strs)}')
                else:
                    p3_args.append(f'{key}={value}')
            
            for key, value in global_args_result.items():
                if key == "PRIMER_PRODUCT_SIZE_RANGE":
                    if isinstance(value, list) and value:
                        range_strs = [f"{r[0]}-{r[1]}" if len(r) >= 2 else str(r[0]) for r in value]
                        p3_args.append(f'{key}={" ".join(range_strs)}')
                else:
                    p3_args.append(f'{key}={value}')
            
            p3_args = sorted(p3_args)
            p3_args.append('=')
            content.append(ui.markdown("### Original input"))
            misprime_lib_result = None
            if params["PRIMER_MISPRIMING_LIBRARY"] != 'NONE':
                misprime_lib_result = params["PRIMER_MISPRIMING_LIBRARY"]
            content.append(
                ui.tags.details(
                    ui.tags.summary("For `primer3-py`"),
                    ui.markdown(f"```json\n{json.dumps({'seq_args': seq_args_result, 'global_args': global_args_result, 'misprime_lib': misprime_lib_result}, indent=2)}\n```"),
                    open=False
                )
            )
            content.append(
                ui.tags.details(
                    ui.tags.summary("For `primer3`"),
                    ui.markdown(f"```{chr(10).join(p3_args)}{chr(10)}```"),
                    open=False
                )
            )

        if params["SCRIPT_SHOW_OUTPUT_FLAT"]:
            content.append(ui.markdown("### Original output"))
            content.append(
                ui.tags.details(
                    ui.tags.summary('JSON Flat'),
                    ui.markdown(f"```json\n{json.dumps(results_dict['results_flat'], indent=2)}\n```"),
                    open=False
                )
            )
        if params["SCRIPT_SHOW_OUTPUT_HIERARCHIZED"]:
            content.append(ui.markdown("### Original output"))
            content.append(
                ui.tags.details(
                    ui.tags.summary('JSON Hierarchized'),
                    ui.markdown(f"```json\n{json.dumps(results, indent=2)}\n```"),
                    open=False
                )
            )
        
        return ui.div(*content)
    
    @output
    @render.ui
    def general_settings_ui():
        task = current_task.get()
        settings = []
        
        settings.append(ui.input_text("PRIMER_PRODUCT_SIZE_RANGE", label_tooltip("PRIMER_PRODUCT_SIZE_RANGE"), **sh_default_values.get("PRIMER_PRODUCT_SIZE_RANGE", {"value": ""}), width="100%"))
        
        settings.append(ui.row(
            ui.column(2, ui.markdown("**[Primer Size](/Help#PRIMER_SIZE)**")),
            ui.column(10,
                ui.row(
                    ui.column(2, ui.input_text("PRIMER_MIN_SIZE", label_tooltip("PRIMER_MIN_SIZE"), **sh_default_values.get("PRIMER_MIN_SIZE", {"value": ""}))),
                    ui.column(2, ui.input_text("PRIMER_OPT_SIZE", label_tooltip("PRIMER_OPT_SIZE"), **sh_default_values.get("PRIMER_OPT_SIZE", {"value": ""}))),
                    ui.column(2, ui.input_text("PRIMER_MAX_SIZE", label_tooltip("PRIMER_MAX_SIZE"), **sh_default_values.get("PRIMER_MAX_SIZE", {"value": ""}))),
                    ui.column(6)
                )
            ),
        ))
        settings.append(ui.row(
            ui.column(2, ui.markdown("**[Primer TM](/Help#PRIMER_TM)**")),
            ui.column(10,
                ui.row(
                    ui.column(2, ui.input_text("PRIMER_MIN_TM", label_tooltip("PRIMER_MIN_TM"), **sh_default_values.get("PRIMER_MIN_TM", {"value": ""}))),
                    ui.column(2, ui.input_text("PRIMER_OPT_TM", label_tooltip("PRIMER_OPT_TM"), **sh_default_values.get("PRIMER_OPT_TM", {"value": ""}))),
                    ui.column(2, ui.input_text("PRIMER_MAX_TM", label_tooltip("PRIMER_MAX_TM"), **sh_default_values.get("PRIMER_MAX_TM", {"value": ""}))),
                    ui.column(6, ui.row(
                        ui.column(5, ui.input_text("PRIMER_MAX_DIFF_TM", label_tooltip("PRIMER_MAX_DIFF_TM"), **sh_default_values.get("PRIMER_MAX_DIFF_TM", {"value": ""}))),
                        ui.column(7)
                    ))
                )
            ),
        ))
        settings.append(ui.row(
            ui.column(2, ui.markdown("**[Primer %GC](/Help#PRIMER_GC_PERCENT)**")),
            ui.column(10,
                ui.row(
                    ui.column(2, ui.input_text("PRIMER_MIN_GC", label_tooltip("PRIMER_MIN_GC"), **sh_default_values.get("PRIMER_MIN_GC", {"value": ""}))),
                    ui.column(2, ui.input_text("PRIMER_OPT_GC_PERCENT", label_tooltip("PRIMER_OPT_GC_PERCENT"), **sh_default_values.get("PRIMER_OPT_GC_PERCENT", {"value": ""}))),
                    ui.column(2, ui.input_text("PRIMER_MAX_GC", label_tooltip("PRIMER_MAX_GC"), **sh_default_values.get("PRIMER_MAX_GC", {"value": ""}))),
                    ui.column(6, ui.row(
                    ui.column(2, ui.div(style="height: 1em;"), ui.markdown("[Fix the](/Help#SCRIPT_FIX_PRIMER_END)")),
                    ui.column(3, ui.div(style="height: 1em;"), ui.input_selectize("SCRIPT_FIX_PRIMER_END", "", choices=("5", "3"), selected="5", width="100%")),
                    ui.column(7, ui.div(style="height: 1em;"), label_tooltip("SCRIPT_FIX_PRIMER_END", label="[prime end of the primer](/Help#SCRIPT_FIX_PRIMER_END)"))
                ))
                )
            ),
        ))
        
        settings.append(
            ui.row(
                ui.column(6, ui.input_text("PRIMER_SALT_MONOVALENT", label_tooltip("PRIMER_SALT_MONOVALENT"), **sh_default_values.get("PRIMER_SALT_MONOVALENT", {"value": ""}))),
                ui.column(6, ui.input_text("PRIMER_DNA_CONC", label_tooltip("PRIMER_DNA_CONC"), **sh_default_values.get("PRIMER_DNA_CONC", {"value": ""})))
            )
        )
        settings.append(
            ui.row(
                ui.column(6, ui.input_text("PRIMER_SALT_DIVALENT", label_tooltip("PRIMER_SALT_DIVALENT"), **sh_default_values.get("PRIMER_SALT_DIVALENT", {"value": ""}))),
                ui.column(6, ui.input_text("PRIMER_DNTP_CONC", label_tooltip("PRIMER_DNTP_CONC"), **sh_default_values.get("PRIMER_DNTP_CONC", {"value": ""})))
            ),
        )
        
        settings.append(ui.input_selectize(
            "PRIMER_MISPRIMING_LIBRARY",
            label_tooltip("PRIMER_MISPRIMING_LIBRARY"),
            choices=("NONE", "HUMAN", "RODENT_AND_SIMPLE", "RODENT", "DROSOPHILA"),
            selected="NONE"
        ))
        
        settings.append(ui.markdown("---"))
        settings.append(ui.tooltip(ui.markdown("**Settings File Management** <sup>**?**</sup>"), "Not implemented yet"))
        settings.append(ui.markdown("*To upload or save a settings file from your local computer, choose below:*"))
        settings.extend([
            ui.row(
                ui.column(8, ui.input_text("SCRIPT_SETTINGS_FILE", "Settings file", placeholder="File upload disabled")),
                ui.column(2, ui.input_action_button("activate_settings", "Activate", class_="btn-secondary", width="100%", disabled=True), style="margin-top: 1.5em;"),
                ui.column(2, ui.input_action_button("save_settings", "Save", class_="btn-secondary", width="100%", disabled=True), style="margin-top: 1.5em;"),
            )
        ])
        
        return ui.column(12, *settings)
    
    @output
    @render.ui
    def advanced_settings_ui():
        settings = [
            ui.row(
                ui.column(6,
                    ui.input_text("PRIMER_MAX_POLY_X", label_tooltip("PRIMER_MAX_POLY_X"), **sh_default_values.get("PRIMER_MAX_POLY_X", {"value": ""})),
                    ui.input_text("PRIMER_MAX_NS_ACCEPTED", label_tooltip("PRIMER_MAX_NS_ACCEPTED"), **sh_default_values.get("PRIMER_MAX_NS_ACCEPTED", {"value": ""})),
                    ui.input_text("PRIMER_NUM_RETURN", label_tooltip("PRIMER_NUM_RETURN"), **sh_default_values.get("PRIMER_NUM_RETURN", {"value": ""})),
                    ui.input_text("PRIMER_MAX_SELF_ANY", label_tooltip("PRIMER_MAX_SELF_ANY"), **sh_default_values.get("PRIMER_MAX_SELF_ANY", {"value": ""})),
                ),
                ui.column(6,
                    ui.input_selectize(
                        "SCRIPT_PRIMER_TM_FORMULA",
                        label_tooltip("SCRIPT_PRIMER_TM_FORMULA"),
                        choices=tuple(table_th.keys()),
                        selected=list(table_th.keys())[0]
                    ),
                    ui.input_selectize(
                        "SCRIPT_PRIMER_SALT_CORRECTIONS",
                        label_tooltip("SCRIPT_PRIMER_SALT_CORRECTIONS"),
                        choices=tuple(table_salt.keys()),
                        selected=list(table_salt.keys())[0]
                    ),
                    ui.input_text("PRIMER_GC_CLAMP", label_tooltip("PRIMER_GC_CLAMP"), **sh_default_values.get("PRIMER_GC_CLAMP", {"value": ""})),
                    ui.input_text("PRIMER_MAX_SELF_END", label_tooltip("PRIMER_MAX_SELF_END"), **sh_default_values.get("PRIMER_MAX_SELF_END", {"value": ""})),
                ),
            ),
            ui.row(
                ui.column(6),
                ui.column(6,
                    ui.input_text("PRIMER_MAX_END_STABILITY", label_tooltip("PRIMER_MAX_END_STABILITY"), **sh_default_values.get("PRIMER_MAX_END_STABILITY", {"value": ""})),
                ),
            ),
            ui.row(
                ui.column(6,
                    ui.input_text("PRIMER_MAX_LIBRARY_MISPRIMING", label_tooltip("PRIMER_MAX_LIBRARY_MISPRIMING"), **sh_default_values.get("PRIMER_MAX_LIBRARY_MISPRIMING", {"value": ""})),
                    ui.input_text("PRIMER_MAX_TEMPLATE_MISPRIMING", label_tooltip("PRIMER_MAX_TEMPLATE_MISPRIMING"), **sh_default_values.get("PRIMER_MAX_TEMPLATE_MISPRIMING", {"value": ""})),
                    ui.input_text("SCRIPT_PRIMER_NAME_ACRONYM_LEFT", label_tooltip("SCRIPT_PRIMER_NAME_ACRONYM_LEFT"), **sh_default_values.get("SCRIPT_PRIMER_NAME_ACRONYM_LEFT", {"value": ""})),
                    ui.input_text("SCRIPT_PRIMER_NAME_ACRONYM_RIGHT", label_tooltip("SCRIPT_PRIMER_NAME_ACRONYM_RIGHT"), **sh_default_values.get("SCRIPT_PRIMER_NAME_ACRONYM_RIGHT", {"value": ""})),
                ),
                ui.column(6,
                    ui.input_text("PRIMER_PAIR_MAX_LIBRARY_MISPRIMING", label_tooltip("PRIMER_PAIR_MAX_LIBRARY_MISPRIMING"), **sh_default_values.get("PRIMER_PAIR_MAX_LIBRARY_MISPRIMING", {"value": ""})),
                    ui.input_text("PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING", label_tooltip("PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING"), **sh_default_values.get("PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING", {"value": ""})),
                    ui.input_text("SCRIPT_PRIMER_NAME_ACRONYM_INTERNAL", label_tooltip("SCRIPT_PRIMER_NAME_ACRONYM_INTERNAL"), **sh_default_values.get("SCRIPT_PRIMER_NAME_ACRONYM_INTERNAL", {"value": ""})),
                    ui.input_text("SCRIPT_PRIMER_NAME_ACRONYM_SPACER", label_tooltip("SCRIPT_PRIMER_NAME_ACRONYM_SPACER"), **sh_default_values.get("SCRIPT_PRIMER_NAME_ACRONYM_SPACER", {"value": ""})),
                ),
            ),
            ui.row(
                ui.column(2, ui.markdown("**Product Tm:**")),
                ui.column(10,
                    ui.row(
                        ui.column(4, ui.input_text("PRIMER_PRODUCT_MIN_TM", label_tooltip("PRIMER_PRODUCT_MIN_TM"), **sh_default_values.get("PRIMER_PRODUCT_MIN_TM", {"value": ""}))),
                        ui.column(4, ui.input_text("PRIMER_PRODUCT_OPT_TM", label_tooltip("PRIMER_PRODUCT_OPT_TM"), **sh_default_values.get("PRIMER_PRODUCT_OPT_TM", {"value": ""}))),
                        ui.column(4, ui.input_text("PRIMER_PRODUCT_MAX_TM", label_tooltip("PRIMER_PRODUCT_MAX_TM"), **sh_default_values.get("PRIMER_PRODUCT_MAX_TM", {"value": ""}))),
                    )
                ),
            ),
            ui.row(
                ui.column(2, ui.markdown("**Product Size (Opt):**")),
                ui.column(10,
                    ui.row(
                        ui.column(4),
                        ui.column(4, ui.input_text("PRIMER_PRODUCT_SIZE_OPT", label_tooltip("PRIMER_PRODUCT_SIZE_OPT"), **sh_default_values.get("PRIMER_PRODUCT_SIZE_OPT", {"value": ""}))),
                        ui.column(4),
                    )
                ),
            ),
            ui.row(
                ui.column(4, ui.input_checkbox("SCRIPT_PRIMER_LIBERAL_BASE", label_tooltip("SCRIPT_PRIMER_LIBERAL_BASE"))),
                ui.column(4, ui.input_checkbox("SCRIPT_PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS", label_tooltip("SCRIPT_PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS"))),
                ui.column(4, ui.input_checkbox("SCRIPT_PRIMER_LOWERCASE_MASKING", label_tooltip("SCRIPT_PRIMER_LOWERCASE_MASKING"))),
            ),
            
            ui.markdown("---"),
            ui.markdown("**Sequencing:**"),
            ui.row(
                ui.column(6,
                    ui.input_text("SCRIPT_SEQUENCING_LEAD", label_tooltip("SCRIPT_SEQUENCING_LEAD"), **sh_default_values.get("SCRIPT_SEQUENCING_LEAD", {"value": ""})),
                    ui.input_text("SCRIPT_SEQUENCING_SPACING", label_tooltip("SCRIPT_SEQUENCING_SPACING"), **sh_default_values.get("SCRIPT_SEQUENCING_SPACING", {"value": ""})),
                ),
                ui.column(6,
                    ui.input_text("SCRIPT_SEQUENCING_ACCURACY", label_tooltip("SCRIPT_SEQUENCING_ACCURACY"), **sh_default_values.get("SCRIPT_SEQUENCING_ACCURACY", {"value": ""})),
                    ui.input_text("SCRIPT_SEQUENCING_INTERVAL", label_tooltip("SCRIPT_SEQUENCING_INTERVAL"), **sh_default_values.get("SCRIPT_SEQUENCING_INTERVAL", {"value": ""})),
                ),
            ),
            ui.row(
                ui.column(6,
                    ui.input_text("SCRIPT_SEQUENCING_REVERSE", label_tooltip("SCRIPT_SEQUENCING_REVERSE"), **sh_default_values.get("SCRIPT_SEQUENCING_REVERSE", {"value": ""})),
                ),
                ui.column(6),
            ),
            
            ui.markdown("---"),
            ui.row(
                ui.column(4,
                    ui.markdown("**Show sequence block:**"),
                    ui.input_checkbox("SCRIPT_SEQUENCE_BLOCK_PAIRS", "Only on pair design", value=True),
                    ui.input_checkbox("SCRIPT_SEQUENCE_BLOCK_FIRST", "Only on first entry", value=True),
                ),
                ui.column(4,
                    ui.input_checkbox("SCRIPT_SHOW_INPUT", "Show original input", value=False),
                ),
                ui.column(4,
                    ui.markdown("**Show output in JSON format:**"),
                    ui.input_radio_buttons(
                        "SCRIPT_SHOW_OUTPUT",
                        None,
                        choices={"NONE": "No", "FLAT": "Flat", "HIERARCHIZED": "Hierarchized"},
                        selected="NONE",
                        inline=False
                    ),
                ),
            ),
        ]
        return ui.column(12, *settings)
    
    @output
    @render.ui
    def penalty_weights_ui():
        for_primers = [
            ui.markdown("**For Primers**"),
            ui.input_text("PRIMER_WT_TM_LT", label_tooltip("PRIMER_WT_TM_LT"), **sh_default_values.get("PRIMER_WT_TM_LT", {"value": ""})),
            ui.input_text("PRIMER_WT_TM_GT", label_tooltip("PRIMER_WT_TM_GT"), **sh_default_values.get("PRIMER_WT_TM_GT", {"value": ""})),
            ui.input_text("PRIMER_WT_SIZE_LT", label_tooltip("PRIMER_WT_SIZE_LT"), **sh_default_values.get("PRIMER_WT_SIZE_LT", {"value": ""})),
            ui.input_text("PRIMER_WT_SIZE_GT", label_tooltip("PRIMER_WT_SIZE_GT"), **sh_default_values.get("PRIMER_WT_SIZE_GT", {"value": ""})),
            ui.input_text("PRIMER_WT_GC_PERCENT_LT", label_tooltip("PRIMER_WT_GC_PERCENT_LT"), **sh_default_values.get("PRIMER_WT_GC_PERCENT_LT", {"value": ""})),
            ui.input_text("PRIMER_WT_GC_PERCENT_GT", label_tooltip("PRIMER_WT_GC_PERCENT_GT"), **sh_default_values.get("PRIMER_WT_GC_PERCENT_GT", {"value": ""})),
            ui.input_text("PRIMER_WT_REP_SIM", label_tooltip("PRIMER_WT_REP_SIM"), **sh_default_values.get("PRIMER_WT_REP_SIM", {"value": ""})),
            ui.input_text("PRIMER_WT_COMPL_ANY", label_tooltip("PRIMER_WT_COMPL_ANY"), **sh_default_values.get("PRIMER_WT_COMPL_ANY", {"value": ""})),
            ui.input_text("PRIMER_WT_COMPL_END", label_tooltip("PRIMER_WT_COMPL_END"), **sh_default_values.get("PRIMER_WT_COMPL_END", {"value": ""})),
            ui.input_text("PRIMER_WT_TEMPLATE_MISPRIMING", label_tooltip("PRIMER_WT_TEMPLATE_MISPRIMING"), **sh_default_values.get("PRIMER_WT_TEMPLATE_MISPRIMING", {"value": ""})),
            ui.input_text("PRIMER_WT_NUM_NS", label_tooltip("PRIMER_WT_NUM_NS"), **sh_default_values.get("PRIMER_WT_NUM_NS", {"value": ""})),
            ui.input_text("PRIMER_WT_SEQ_QUAL", label_tooltip("PRIMER_WT_SEQ_QUAL"), **sh_default_values.get("PRIMER_WT_SEQ_QUAL", {"value": ""})),
            ui.input_text("PRIMER_WT_END_QUAL", label_tooltip("PRIMER_WT_END_QUAL"), **sh_default_values.get("PRIMER_WT_END_QUAL", {"value": ""})),
            ui.input_text("PRIMER_WT_POS_PENALTY", label_tooltip("PRIMER_WT_POS_PENALTY"), **sh_default_values.get("PRIMER_WT_POS_PENALTY", {"value": ""})),
            ui.input_text("PRIMER_WT_END_STABILITY", label_tooltip("PRIMER_WT_END_STABILITY"), **sh_default_values.get("PRIMER_WT_END_STABILITY", {"value": ""})),
            ui.input_text("PRIMER_INSIDE_PENALTY", label_tooltip("PRIMER_INSIDE_PENALTY"), **sh_default_values.get("PRIMER_INSIDE_PENALTY", {"value": ""})),
            ui.input_text("PRIMER_OUTSIDE_PENALTY", label_tooltip("PRIMER_OUTSIDE_PENALTY"), **sh_default_values.get("PRIMER_OUTSIDE_PENALTY", {"value": ""})),
        ]
        
        for_pairs = [
            ui.markdown("**For Primer Pairs**"),
            ui.input_text("PRIMER_PAIR_WT_PRODUCT_TM_LT", label_tooltip("PRIMER_PAIR_WT_PRODUCT_TM_LT"), **sh_default_values.get("PRIMER_PAIR_WT_PRODUCT_TM_LT", {"value": ""})),
            ui.input_text("PRIMER_PAIR_WT_PRODUCT_TM_GT", label_tooltip("PRIMER_PAIR_WT_PRODUCT_TM_GT"), **sh_default_values.get("PRIMER_PAIR_WT_PRODUCT_TM_GT", {"value": ""})),
            ui.input_text("PRIMER_PAIR_WT_PRODUCT_SIZE_LT", label_tooltip("PRIMER_PAIR_WT_PRODUCT_SIZE_LT"), **sh_default_values.get("PRIMER_PAIR_WT_PRODUCT_SIZE_LT", {"value": ""})),
            ui.input_text("PRIMER_PAIR_WT_PRODUCT_SIZE_GT", label_tooltip("PRIMER_PAIR_WT_PRODUCT_SIZE_GT"), **sh_default_values.get("PRIMER_PAIR_WT_PRODUCT_SIZE_GT", {"value": ""})),
            ui.input_text("PRIMER_PAIR_WT_COMPL_ANY", label_tooltip("PRIMER_PAIR_WT_COMPL_ANY"), **sh_default_values.get("PRIMER_PAIR_WT_COMPL_ANY", {"value": ""})),
            ui.input_text("PRIMER_PAIR_WT_COMPL_END", label_tooltip("PRIMER_PAIR_WT_COMPL_END"), **sh_default_values.get("PRIMER_PAIR_WT_COMPL_END", {"value": ""})),
            ui.input_text("PRIMER_PAIR_WT_TEMPLATE_MISPRIMING", label_tooltip("PRIMER_PAIR_WT_TEMPLATE_MISPRIMING"), **sh_default_values.get("PRIMER_PAIR_WT_TEMPLATE_MISPRIMING", {"value": ""})),
            ui.input_text("PRIMER_PAIR_WT_DIFF_TM", label_tooltip("PRIMER_PAIR_WT_DIFF_TM"), **sh_default_values.get("PRIMER_PAIR_WT_DIFF_TM", {"value": ""})),
            ui.input_text("PRIMER_PAIR_WT_PR_PENALTY", label_tooltip("PRIMER_PAIR_WT_PR_PENALTY"), **sh_default_values.get("PRIMER_PAIR_WT_PR_PENALTY", {"value": ""})),
            ui.input_text("PRIMER_PAIR_WT_IO_PENALTY", label_tooltip("PRIMER_PAIR_WT_IO_PENALTY"), **sh_default_values.get("PRIMER_PAIR_WT_IO_PENALTY", {"value": ""})),
        ]
        
        for_oligos = [
            ui.markdown("**For Hyb Oligos**"),
            ui.input_text("PRIMER_INTERNAL_WT_TM_LT", label_tooltip("PRIMER_INTERNAL_WT_TM_LT"), **sh_default_values.get("PRIMER_INTERNAL_WT_TM_LT", {"value": ""})),
            ui.input_text("PRIMER_INTERNAL_WT_TM_GT", label_tooltip("PRIMER_INTERNAL_WT_TM_GT"), **sh_default_values.get("PRIMER_INTERNAL_WT_TM_GT", {"value": ""})),
            ui.input_text("PRIMER_INTERNAL_WT_SIZE_LT", label_tooltip("PRIMER_INTERNAL_WT_SIZE_LT"), **sh_default_values.get("PRIMER_INTERNAL_WT_SIZE_LT", {"value": ""})),
            ui.input_text("PRIMER_INTERNAL_WT_SIZE_GT", label_tooltip("PRIMER_INTERNAL_WT_SIZE_GT"), **sh_default_values.get("PRIMER_INTERNAL_WT_SIZE_GT", {"value": ""})),
            ui.input_text("PRIMER_INTERNAL_WT_GC_PERCENT_LT", label_tooltip("PRIMER_INTERNAL_WT_GC_PERCENT_LT"), **sh_default_values.get("PRIMER_INTERNAL_WT_GC_PERCENT_LT", {"value": ""})),
            ui.input_text("PRIMER_INTERNAL_WT_GC_PERCENT_GT", label_tooltip("PRIMER_INTERNAL_WT_GC_PERCENT_GT"), **sh_default_values.get("PRIMER_INTERNAL_WT_GC_PERCENT_GT", {"value": ""})),
            ui.input_text("PRIMER_INTERNAL_WT_REP_SIM", label_tooltip("PRIMER_INTERNAL_WT_REP_SIM"), **sh_default_values.get("PRIMER_INTERNAL_WT_REP_SIM", {"value": ""})),
            ui.input_text("PRIMER_INTERNAL_WT_COMPL_ANY", label_tooltip("PRIMER_INTERNAL_WT_COMPL_ANY"), **sh_default_values.get("PRIMER_INTERNAL_WT_COMPL_ANY", {"value": ""})),
            ui.input_text("PRIMER_INTERNAL_WT_SEQ_QUAL", label_tooltip("PRIMER_INTERNAL_WT_SEQ_QUAL"), **sh_default_values.get("PRIMER_INTERNAL_WT_SEQ_QUAL", {"value": ""})),
            ui.input_text("PRIMER_INTERNAL_WT_NUM_NS", label_tooltip("PRIMER_INTERNAL_WT_NUM_NS"), **sh_default_values.get("PRIMER_INTERNAL_WT_NUM_NS", {"value": ""})),
        ]
        
        return ui.row(
            ui.column(4, *for_primers),
            ui.column(4, *for_pairs),
            ui.column(4, *for_oligos),
        )
    
    @output
    @render.ui
    def internal_oligo_ui():
        settings = [
            ui.input_text("PRIMER_INTERNAL_EXCLUDED_REGION", label_tooltip("PRIMER_INTERNAL_EXCLUDED_REGION"), **sh_default_values.get("PRIMER_INTERNAL_EXCLUDED_REGION", {"value": ""})),
            
            ui.row(
                ui.column(2, ui.markdown("**[Hyb Oligo Size](/Help#PRIMER_SIZE)**")),
                ui.column(10,
                    ui.row(
                        ui.column(4, ui.input_text("PRIMER_INTERNAL_MIN_SIZE", label_tooltip("PRIMER_INTERNAL_MIN_SIZE"), **sh_default_values.get("PRIMER_INTERNAL_MIN_SIZE", {"value": ""}))),
                        ui.column(4, ui.input_text("PRIMER_INTERNAL_OPT_SIZE", label_tooltip("PRIMER_INTERNAL_OPT_SIZE"), **sh_default_values.get("PRIMER_INTERNAL_OPT_SIZE", {"value": ""}))),
                        ui.column(4, ui.input_text("PRIMER_INTERNAL_MAX_SIZE", label_tooltip("PRIMER_INTERNAL_MAX_SIZE"), **sh_default_values.get("PRIMER_INTERNAL_MAX_SIZE", {"value": ""}))),
                    )
                ),
            ),
            
            ui.row(
                ui.column(2, ui.markdown("**[Hyb Oligo Tm](/Help#PRIMER_TM)**")),
                ui.column(10,
                    ui.row(
                        ui.column(4, ui.input_text("PRIMER_INTERNAL_MIN_TM", label_tooltip("PRIMER_INTERNAL_MIN_TM"), **sh_default_values.get("PRIMER_INTERNAL_MIN_TM", {"value": ""}))),
                        ui.column(4, ui.input_text("PRIMER_INTERNAL_OPT_TM", label_tooltip("PRIMER_INTERNAL_OPT_TM"), **sh_default_values.get("PRIMER_INTERNAL_OPT_TM", {"value": ""}))),
                        ui.column(4, ui.input_text("PRIMER_INTERNAL_MAX_TM", label_tooltip("PRIMER_INTERNAL_MAX_TM"), **sh_default_values.get("PRIMER_INTERNAL_MAX_TM", {"value": ""}))),
                    )
                ),
            ),
            
            ui.row(
                ui.column(2, ui.markdown("**[Hyb Oligo %GC](/Help#PRIMER_GC_PERCENT)**")),
                ui.column(10,
                    ui.row(
                        ui.column(4, ui.input_text("PRIMER_INTERNAL_MIN_GC", label_tooltip("PRIMER_INTERNAL_MIN_GC"), **sh_default_values.get("PRIMER_INTERNAL_MIN_GC", {"value": ""}))),
                        ui.column(4, ui.input_text("PRIMER_INTERNAL_OPT_GC_PERCENT", label_tooltip("PRIMER_INTERNAL_OPT_GC_PERCENT"), **sh_default_values.get("PRIMER_INTERNAL_OPT_GC_PERCENT", {"value": ""}))),
                        ui.column(4, ui.input_text("PRIMER_INTERNAL_MAX_GC", label_tooltip("PRIMER_INTERNAL_MAX_GC"), **sh_default_values.get("PRIMER_INTERNAL_MAX_GC", {"value": ""}))),
                    )
                ),
            ),
            
            ui.markdown("---"),
            ui.row(
                ui.column(6,
                    ui.input_text("PRIMER_INTERNAL_SALT_MONOVALENT", label_tooltip("PRIMER_INTERNAL_SALT_MONOVALENT"), **sh_default_values.get("PRIMER_INTERNAL_SALT_MONOVALENT", {"value": ""})),
                    ui.input_text("PRIMER_INTERNAL_SALT_DIVALENT", label_tooltip("PRIMER_INTERNAL_SALT_DIVALENT"), **sh_default_values.get("PRIMER_INTERNAL_SALT_DIVALENT", {"value": ""})),
                    ui.input_text("PRIMER_INTERNAL_NUM_NS", label_tooltip("PRIMER_INTERNAL_MAX_NS_ACCEPTED"), **sh_default_values.get("PRIMER_INTERNAL_MAX_NS_ACCEPTED", {"value": ""})),
                    ui.input_text("PRIMER_INTERNAL_SELF_ANY", label_tooltip("PRIMER_INTERNAL_MAX_SELF_ANY"), **sh_default_values.get("PRIMER_INTERNAL_MAX_SELF_ANY", {"value": ""})),
                ),
                ui.column(6,
                    ui.input_text("PRIMER_INTERNAL_DNA_CONC", label_tooltip("PRIMER_INTERNAL_DNA_CONC"), **sh_default_values.get("PRIMER_INTERNAL_DNA_CONC", {"value": ""})),
                    ui.input_text("PRIMER_INTERNAL_DNTP_CONC", label_tooltip("PRIMER_INTERNAL_DNTP_CONC"), **sh_default_values.get("PRIMER_INTERNAL_DNTP_CONC", {"value": ""})),
                    ui.input_text("PRIMER_INTERNAL_MAX_POLY_X", label_tooltip("PRIMER_INTERNAL_MAX_POLY_X"), **sh_default_values.get("PRIMER_INTERNAL_MAX_POLY_X", {"value": ""})),
                    ui.input_text("PRIMER_INTERNAL_SELF_END", label_tooltip("PRIMER_INTERNAL_MAX_SELF_END"), **sh_default_values.get("PRIMER_INTERNAL_MAX_SELF_END", {"value": ""})),
                )
            ),
            
            ui.markdown("---"),
            ui.row(
                ui.column(6, ui.input_text("PRIMER_INTERNAL_MAX_LIBRARY_MISHYB", label_tooltip("PRIMER_INTERNAL_MAX_LIBRARY_MISHYB"), **sh_default_values.get("PRIMER_INTERNAL_MAX_LIBRARY_MISHYB", {"value": ""}))),
                ui.column(6, ui.input_text("PRIMER_INTERNAL_MIN_QUALITY", label_tooltip("PRIMER_INTERNAL_MIN_QUALITY"), **sh_default_values.get("PRIMER_INTERNAL_MIN_QUALITY", {"value": ""})))
            ),
            
            ui.markdown("---"),
            ui.input_selectize(
                "PRIMER_INTERNAL_MISHYB_LIBRARY",
                label_tooltip("PRIMER_INTERNAL_MISHYB_LIBRARY"),
                choices=("NONE", "HUMAN", "RODENT_AND_SIMPLE", "RODENT", "DROSOPHILA"),
                selected="NONE"
            ),
        ]
        return ui.column(12, *settings)
    
    
    @output
    @render.ui
    def sequence_display():
        seq = input.SEQUENCE_TEMPLATE()
        if seq:
            formatted = sequence_block(seq)
            return ui.HTML(f"<div style='margin: 1em 0; padding: 1em; background-color: #f5f5f5; border-radius: 0.25em;'>{formatted}</div>")
        return ui.div()
    
    @output
    @render.ui
    def main_content_ui():
        task = input.task()
        
        if task == "Primer_Check":
            return ui.div(
                ui.row(
                    ui.column(
                        12,
                        ui.input_text(
                            "SEQUENCE_PRIMER",
                            "Primer to test",
                            value=""
                        ),
                    )
                ),
                class_="tab-content"
            )
        else:
            return ui.div(
                ui.row(
                    ui.column(
                        12,
                        ui.input_text_area(
                            "SEQUENCE_TEMPLATE",
                            label_tooltip("SEQUENCE_TEMPLATE"),
                            value="",
                            rows=5,
                            width="100%"
                        ),
                    )
                ),
                ui.markdown("---"),
                ui.row(
                    ui.column(3,
                        ui.row(
                            ui.tooltip(ui.markdown("**Mark selected region:** <sup>**?**</sup>"), "Not implemented yet")
                        )
                    ),
                    ui.column(6,
                        ui.row(
                            ui.column(3, ui.input_action_button("mark_excluded", "< >", width="100%", disabled=True), style="text-align: center;"),
                            ui.column(3, ui.input_action_button("mark_target", "[ ]", width="100%", disabled=True), style="text-align: center;"),
                            ui.column(3, ui.input_action_button("mark_included", "{ }", width="100%", disabled=True), style="text-align: center;"),
                            ui.column(3, ui.input_action_button("mark_clear", "Clear", width="100%", disabled=True), style="text-align: center;"),
                        )
                    ),
                    ui.column(3,
                        ui.row(
                            ui.column(3),
                            ui.column(9, ui.input_action_button("save_sequence", "Save Sequence", width="100%", disabled=True), style="text-align: right;")
                        )
                    ),
                ),
                ui.div(style="height: 1em;"),
                ui.output_ui("regions_ui"),
                ui.output_ui("detection_options_ui"),
                class_="tab-content"
            )
    
    @output
    @render.ui
    def regions_ui():
        task = input.task()
        flags = get_task_region_flags(task)
        show_excluded = flags["show_excluded"]
        show_target = flags["show_target"]
        show_included = flags["show_included"]
        
        cols = []
        
        if show_excluded:
            cols.append(
                ui.column(4,
                    ui.row(
                        ui.column(1, ui.div(style="height: 2em;"), ui.span("<", style="color: #999; font-size: 0.85em; font-weight: bold;")),
                        ui.column(10, ui.input_text("SCRIPT_EXCLUDED_REGION", label_tooltip("SCRIPT_EXCLUDED_REGION"), value="")),
                        ui.column(1, ui.div(style="height: 2em;"), ui.span(">", style="color: #999; font-size: 0.85em; font-weight: bold;"))
                    )
                )
            )
        else:
            cols.append(ui.column(4, ui.div()))
            
        if show_target:
            cols.append(
                ui.column(4,
                    ui.row(
                        ui.column(1, ui.div(style="height: 2em;"), ui.span("[", style="color: #999; font-size: 0.85em; font-weight: bold;")),
                        ui.column(10, ui.input_text("SCRIPT_TARGET", label_tooltip("SCRIPT_TARGET"), value="")),
                        ui.column(1, ui.div(style="height: 2em;"), ui.span("]", style="color: #999; font-size: 0.85em; font-weight: bold;"))
                    )
                )
            )
        else:
            cols.append(ui.column(4, ui.div()))
            
        if show_included:
            cols.append(
                ui.column(4,
                    ui.row(
                        ui.column(1, ui.div(style="height: 2em;"), ui.span("{", style="color: #999; font-size: 0.85em; font-weight: bold;")),
                        ui.column(10, ui.input_text("SCRIPT_INCLUDED_REGION", label_tooltip("SCRIPT_INCLUDED_REGION"), value="")),
                        ui.column(1, ui.div(style="height: 2em;"), ui.span("}", style="color: #999; font-size: 0.85em; font-weight: bold;"))
                    )
                )
            )
        else:
            cols.append(ui.column(4, ui.div()))
        
        return ui.row(*cols)
    
    @output
    @render.ui
    def detection_options_ui():
        if input.task() == "Detection":
            return ui.div(
                ui.markdown("---"),
                ui.row(
                    ui.column(4, 
                        ui.input_checkbox("SCRIPT_DETECTION_PICK_LEFT", label_tooltip("SCRIPT_DETECTION_PICK_LEFT"), **sh_default_values.get("SCRIPT_DETECTION_PICK_LEFT", {"value": True})),
                        ui.input_text("SEQUENCE_PRIMER", label_tooltip("SEQUENCE_PRIMER"), value="")
                    ),
                    ui.column(4,
                        ui.input_checkbox("SCRIPT_DETECTION_PICK_HYB_PROBE", label_tooltip("SCRIPT_DETECTION_PICK_HYB_PROBE"), **sh_default_values.get("SCRIPT_DETECTION_PICK_HYB_PROBE", {"value": False})),
                        ui.input_text("SEQUENCE_INTERNAL_OLIGO", label_tooltip("SEQUENCE_INTERNAL_OLIGO"), value="")
                    ),
                    ui.column(4,
                        ui.input_checkbox("SCRIPT_DETECTION_PICK_RIGHT", label_tooltip("SCRIPT_DETECTION_PICK_RIGHT"), **sh_default_values.get("SCRIPT_DETECTION_PICK_RIGHT", {"value": True})),
                        ui.input_text("SEQUENCE_PRIMER_REVCOMP", label_tooltip("SEQUENCE_PRIMER_REVCOMP"), value="")
                    )
                )
            )
        return ui.div()
    
    @output
    @render.ui
    def primer_check_options_ui():
        task = input.task()
        if task == "Primer_List":
            return ui.div(
                ui.markdown("---"),
                ui.markdown("**Primer_List Format** (paste primer pairs, one pair per line)"),
                ui.input_text_area(
                    "SEQUENCE_PRIMER_LIST",
                    "Primers (format: LEFT_SEQ,RIGHT_SEQ or PRIMER_SEQ)",
                    value="",
                    rows=5
                )
            )
        return ui.div()
    
    @output
    @render.ui
    def sequence_quality_ui():
        left_col = ui.column(4,
            ui.input_numeric("PRIMER_FIRST_BASE_INDEX", label_tooltip("PRIMER_FIRST_BASE_INDEX"), **sh_default_values.get("PRIMER_FIRST_BASE_INDEX", {"value": 0})),
            ui.input_text("PRIMER_START_CODON_POSITION", label_tooltip("PRIMER_START_CODON_POSITION"), **sh_default_values.get("PRIMER_START_CODON_POSITION", {"value": ""})),
            ui.input_numeric("PRIMER_MIN_QUALITY", label_tooltip("PRIMER_MIN_QUALITY"), **sh_default_values.get("PRIMER_MIN_QUALITY", {"value": 0})),
            ui.input_numeric("PRIMER_MIN_END_QUALITY", label_tooltip("PRIMER_MIN_END_QUALITY"), **sh_default_values.get("PRIMER_MIN_END_QUALITY", {"value": 0})),
            ui.input_numeric("PRIMER_QUALITY_RANGE_MIN", label_tooltip("PRIMER_QUALITY_RANGE_MIN"), **sh_default_values.get("PRIMER_QUALITY_RANGE_MIN", {"value": 0})),
            ui.input_numeric("PRIMER_QUALITY_RANGE_MAX", label_tooltip("PRIMER_QUALITY_RANGE_MAX"), **sh_default_values.get("PRIMER_QUALITY_RANGE_MAX", {"value": 0})),
        )
        right_col = ui.column(8,
            ui.markdown("[Sequence Quality:](/Help#PRIMER_SEQUENCE_QUALITY)"),
            ui.input_text_area(
                "PRIMER_SEQUENCE_QUALITY",
                label="",
                value=sh_default_values.get("PRIMER_SEQUENCE_QUALITY", {}).get("value", ""),
                rows=10,
                width="100%"
            )
        )
        return ui.row(left_col, right_col)
    
    @reactive.Effect
    @reactive.event(input.pick_primers)
    def _():
        seq_args = {}
        global_args = {}
        params_dict = {}
        misprime_lib = None
        mishyb_lib = None
        
        try:
            form_state.set(capture_form_state())
            def to_float(val, default):
                try:
                    return float(val) if val else default
                except (ValueError, TypeError):
                    return default
            
            def to_int(val, default):
                try:
                    return int(float(val)) if val else default
                except (ValueError, TypeError):
                    return default
            
            def get_input(key):
                try:
                    attr = getattr(input, key, None)
                    if attr is None:
                        return ""
                    return attr() if callable(attr) else attr
                except:
                    return ""
            
            def convert_value(key, val):
                if key not in sh_default_values:
                    return val
                default_val = sh_default_values[key].get("value")
                if isinstance(default_val, int):
                    return to_int(val, default_val)
                elif isinstance(default_val, float):
                    return to_float(val, default_val)
                return val if val else default_val
            
            task = input.task()
            
            for key in sh_default_values:
                params_dict[key] = convert_value(key, get_input(key))
            
            seq_template = input.SEQUENCE_TEMPLATE().strip()
            
            if any(char.isdigit() for char in seq_template):
                seq_template = ''.join(filter(lambda c: not c.isdigit(), seq_template))
            if any(char.isspace() for char in seq_template):
                seq_template = ''.join(filter(lambda c: not c.isspace(), seq_template))
            
            fix_end_val = get_input("SCRIPT_FIX_PRIMER_END")
            params_dict.update({
                "SCRIPT_TASK": task,
                "SCRIPT_SEQUENCE_ID": get_input("SCRIPT_SEQUENCE_ID"),
                "SEQUENCE_TEMPLATE": seq_template,
                "SCRIPT_FIX_PRIMER_END": int(fix_end_val) if fix_end_val else 3,
            })
            
            validation_errors = []
            
            tm_formula_name = get_input("SCRIPT_PRIMER_TM_FORMULA")
            salt_corr_name = get_input("SCRIPT_PRIMER_SALT_CORRECTIONS")
            params_dict["SCRIPT_PRIMER_TM_FORMULA"] = table_th.get(tm_formula_name, 0)
            params_dict["SCRIPT_PRIMER_SALT_CORRECTIONS"] = table_salt.get(salt_corr_name, 0)
            
            params_dict.update({
                "SCRIPT_PRIMER_LIBERAL_BASE": bool(get_input("SCRIPT_PRIMER_LIBERAL_BASE")),
                "SCRIPT_PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS": bool(get_input("SCRIPT_PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS")),
                "SCRIPT_PRIMER_LOWERCASE_MASKING": bool(get_input("SCRIPT_PRIMER_LOWERCASE_MASKING")),
                "SCRIPT_SEQUENCE_BLOCK_PAIRS": bool(get_input("SCRIPT_SEQUENCE_BLOCK_PAIRS")),
                "SCRIPT_SEQUENCE_BLOCK_FIRST": bool(get_input("SCRIPT_SEQUENCE_BLOCK_FIRST")),
                "SCRIPT_SHOW_SEQUENCE": bool(get_input("SCRIPT_SHOW_SEQUENCE")),
                "SCRIPT_SHOW_INPUT": bool(get_input("SCRIPT_SHOW_INPUT")),
                "SCRIPT_DETECTION_PICK_LEFT": bool(get_input("SCRIPT_DETECTION_PICK_LEFT")),
                "SCRIPT_DETECTION_PICK_HYB_PROBE": bool(get_input("SCRIPT_DETECTION_PICK_HYB_PROBE")),
                "SCRIPT_DETECTION_PICK_RIGHT": bool(get_input("SCRIPT_DETECTION_PICK_RIGHT")),
            })
            
            output_format = get_input("SCRIPT_SHOW_OUTPUT")
            params_dict["SCRIPT_SHOW_OUTPUT_FLAT"] = bool(output_format == "FLAT")
            params_dict["SCRIPT_SHOW_OUTPUT_HIERARCHIZED"] = bool(output_format == "HIERARCHIZED")
            
            params_dict["PRIMER_MISPRIMING_LIBRARY"] = get_input("PRIMER_MISPRIMING_LIBRARY")
            params_dict["PRIMER_INTERNAL_MISHYB_LIBRARY"] = get_input("PRIMER_INTERNAL_MISHYB_LIBRARY")
            
            for key, value in sh_static_values.items():
                if key.startswith("SEQUENCE_"):
                    seq_args[key] = value
                elif key.startswith("PRIMER_") and "_MISPRIMING_LIBRARY" not in key and "_MISHYB_LIBRARY" not in key:
                    global_args[key] = value

            for key, value in params_dict.items():
                if key.startswith("SEQUENCE_") and key != "SEQUENCE_TEMPLATE" and value:
                    seq_args[key] = value
                elif key.startswith("PRIMER_") and "_MISPRIMING_LIBRARY" not in key and "_MISHYB_LIBRARY" not in key and value:
                    global_args[key] = value
            

            if task not in ["Primer_Check"]:
                flags = get_task_region_flags(task)
                regions_to_process = []
                if flags["show_excluded"]:
                    regions_to_process.append("SEQUENCE_EXCLUDED_REGION")
                if flags["show_target"]:
                    regions_to_process.append("SEQUENCE_TARGET")
                if flags["show_included"]:
                    regions_to_process.append("SEQUENCE_INCLUDED_REGION")
                
                for region_key in regions_to_process:
                    if region_key == "SEQUENCE_TARGET":
                        input_key = "SCRIPT_TARGET"
                    elif region_key == "SEQUENCE_EXCLUDED_REGION":
                        input_key = "SCRIPT_EXCLUDED_REGION"
                    elif region_key == "SEQUENCE_INCLUDED_REGION":
                        input_key = "SCRIPT_INCLUDED_REGION"
                    region_input = get_input(input_key)
                    if region_input and region_input.strip():
                        try:
                            parsed_regions = ranges_to_list(region_input.strip())
                            if parsed_regions:
                                seq_args[region_key] = parsed_regions
                                params_dict[region_key] = parsed_regions
                        except (ValueError, IndexError) as e:
                            validation_errors.append(f"Invalid {region_key.replace('SEQUENCE_', '').lower()} format: {str(e)}")
                
                if task == "Detection":
                    pick_left = 1 if params_dict.get("SCRIPT_DETECTION_PICK_LEFT") else 0
                    pick_internal = 1 if params_dict.get("SCRIPT_DETECTION_PICK_HYB_PROBE") else 0
                    pick_right = 1 if params_dict.get("SCRIPT_DETECTION_PICK_RIGHT") else 0
                    
                    global_args["PRIMER_PICK_LEFT_PRIMER"] = pick_left
                    global_args["PRIMER_PICK_INTERNAL_OLIGO"] = pick_internal
                    global_args["PRIMER_PICK_RIGHT_PRIMER"] = pick_right
                    
                    if get_input("SEQUENCE_PRIMER"):
                        seq_args["SEQUENCE_PRIMER"] = get_input("SEQUENCE_PRIMER")
                    if get_input("SEQUENCE_INTERNAL_OLIGO"):
                        seq_args["SEQUENCE_INTERNAL_OLIGO"] = get_input("SEQUENCE_INTERNAL_OLIGO")
                    if get_input("SEQUENCE_PRIMER_REVCOMP"):
                        seq_args["SEQUENCE_PRIMER_REVCOMP"] = get_input("SEQUENCE_PRIMER_REVCOMP")
            
            if task == "Primer_Check":
                primer_seq = get_input("SEQUENCE_PRIMER").strip()
                if primer_seq:
                    seq_args["SEQUENCE_TEMPLATE"] = primer_seq
                global_args["PRIMER_TM_FORMULA"] = 0
                global_args["PRIMER_SALT_CORRECTIONS"] = 0
            elif task == "Primer_List":
                primer_list_input = get_input("SEQUENCE_PRIMER_LIST").strip()
                if not primer_list_input:
                    raise ValueError("Primer_List mode requires primers. Paste primer pairs.")
                
                primer_pairs = []
                for line in primer_list_input.split("\n"):
                    line = line.strip()
                    if not line:
                        continue
                    parts = line.split(",")
                    if len(parts) == 2:
                        primer_pairs.append((parts[0].strip(), parts[1].strip()))
                    elif len(parts) == 1:
                        primer_pairs.append((parts[0].strip(), ""))
                
                if not primer_pairs:
                    raise ValueError("No valid primer pairs found. Use format: LEFT_SEQ,RIGHT_SEQ")
                
                seq_args["PRIMER_LIST"] = primer_pairs
                global_args["PRIMER_TM_FORMULA"] = table_th.get(tm_formula_name, 0)
                global_args["PRIMER_SALT_CORRECTIONS"] = table_salt.get(salt_corr_name, 0)
            else:
                global_args["PRIMER_TM_FORMULA"] = table_th.get(tm_formula_name, 0)
                global_args["PRIMER_SALT_CORRECTIONS"] = table_salt.get(salt_corr_name, 0)
            
            misprime_lib = None
            if params_dict.get("PRIMER_MISPRIMING_LIBRARY") and params_dict["PRIMER_MISPRIMING_LIBRARY"] != 'NONE':
                misprime_lib = getattr(misprime_libs, params_dict["PRIMER_MISPRIMING_LIBRARY"])
            
            mishyb_lib = None
            if params_dict.get("PRIMER_INTERNAL_MISHYB_LIBRARY") and params_dict["PRIMER_INTERNAL_MISHYB_LIBRARY"] != 'NONE':
                mishyb_lib = getattr(misprime_libs, params_dict["PRIMER_INTERNAL_MISHYB_LIBRARY"])

            if params_dict.get("SCRIPT_PRIMER_LIBERAL_BASE"):
                global_args["PRIMER_LIBERAL_BASE"] = 1
            else:
                global_args["PRIMER_LIBERAL_BASE"] = 0
            
            if params_dict.get("SCRIPT_PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS"):
                global_args["PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS"] = 1
            else:
                global_args["PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS"] = 0
            
            if params_dict.get("SCRIPT_PRIMER_LOWERCASE_MASKING"):
                global_args["PRIMER_LOWERCASE_MASKING"] = 1
            else:
                global_args["PRIMER_LOWERCASE_MASKING"] = 0

            global_args["PRIMER_TASK"] = primer_task.get(task, 0)
            seq_args["SEQUENCE_TEMPLATE"] = seq_template
            
            if "PRIMER_PRODUCT_SIZE_RANGE" in global_args:
                global_args["PRIMER_PRODUCT_SIZE_RANGE"] = ranges_to_list(global_args["PRIMER_PRODUCT_SIZE_RANGE"])
            
            if not seq_template:
                validation_errors.append("Template sequence is empty. Enter a DNA sequence.")
            
            if validation_errors:
                raise ValueError("\n".join(validation_errors))

            result = design_primers(seq_args, dict(global_args), misprime_lib=misprime_lib, mishyb_lib=mishyb_lib)
            
            hierarchized_result = hierarchize(result)

            results_data.set({
                "results_flat": result,
                "results": hierarchized_result,
                "params": params_dict,
                "seq_args": seq_args,
                "global_args": global_args,
                "misprime_lib": misprime_lib,
                "json_output_format": output_format,
                "task": task
            })
            show_results.set(True)
            
        except Exception as e:
            import traceback
            results_data.set({
                "error": str(e),
                "traceback": traceback.format_exc(),
                "params": params_dict,
                "seq_args": seq_args,
                "global_args": global_args,
                "misprime_lib": misprime_lib
            })
            show_results.set(True)


main_app = App(app_ui, server)

def root_redirect(request):
    return RedirectResponse(url="/Primer3")

app = Starlette(
    routes=[
        Route("/", root_redirect),
        Mount("/Primer3", app=main_app),
        Mount("/Help", app=help_app),
        Mount("/About", app=about_app),
    ]
)