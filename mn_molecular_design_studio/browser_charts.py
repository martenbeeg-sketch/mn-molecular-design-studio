"""Shared drawing and selection conventions for recorded Data Browser measurements."""
from html import escape

SERIES = ("#28745d", "#526cc5", "#c17023", "#974e92", "#4085a0", "#827331")
GRID = "#dceae6"
BACKGROUND = "#f6faf8"
INK = "#31524c"
HEIGHT = 286


def selection_plot(trace, x_title, y_title):
    import plotly.graph_objects as go

    trace.update(marker_color=SERIES[0], selected=dict(marker=dict(color="#bf6527", opacity=1)),
                 unselected=dict(marker=dict(opacity=.25)))
    figure = go.Figure(trace)
    # Streamlit disables individual clicks when Plotly starts in box/lasso mode.
    figure.update_layout(height=HEIGHT, margin=dict(t=30, l=8, r=14, b=4), dragmode="pan",
                         clickmode="event+select", bargap=.09, showlegend=False,
                         xaxis_title=escape(x_title), yaxis_title=escape(y_title),
                         plot_bgcolor=BACKGROUND, font=dict(color=INK, size=12))
    figure.update_xaxes(automargin=True, gridcolor=GRID, zeroline=False)
    figure.update_yaxes(automargin=True, gridcolor=GRID, zeroline=False)
    return figure


def selected_points(figure, key):
    import streamlit as st

    event = st.plotly_chart(figure, width="stretch", on_select="rerun", key=key,
        selection_mode=("points", "box", "lasso"),
        config={"displaylogo": False, "scrollZoom": False, "displayModeBar": True,
                "modeBarButtonsToRemove": ["zoomIn2d", "zoomOut2d", "zoom2d", "autoScale2d", "toImage"]})
    return event.selection.point_indices


def line_style():
    return {"height": HEIGHT, "config": {
        "view": {"fill": BACKGROUND, "stroke": GRID},
        "axis": {"gridColor": GRID, "labelColor": INK, "titleColor": INK},
        "legend": {"labelColor": INK},
    }}
