# Shared R presentation adapter; no filtering, fitting or numeric conversion.
.report_visual_assets <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  if (!length(files)) stop('Cannot locate shared visualization assets')
  dirname(normalizePath(tail(files, 1)[[1]], mustWork = TRUE))
})
report_visual_theme <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) cached <<- jsonlite::fromJSON(file.path(.report_visual_assets, 'visualization_theme.json'), simplifyVector = FALSE)
    cached
  }
})
report_category_styles <- function(labels) {
  theme <- report_visual_theme()
  hashes <- vapply(as.character(labels), function(label) {
    value <- 0
    for (point in utf8ToInt(enc2utf8(label))) value <- (value * 131 + point) %% 2147483647
    value
  }, numeric(1))
  colors <- unlist(theme$categorical)
  shape_index <- (hashes * 17 + floor(hashes / length(colors))) %% length(theme$symbols) + 1
  list(colors = setNames(colors[hashes %% length(colors) + 1], labels),
       shapes = setNames(unlist(theme$r_shapes)[shape_index], labels),
       symbols = setNames(unlist(theme$symbols)[shape_index], labels))
}
report_style_widget <- function(widget) {
  assets <- .report_visual_assets
  theme_json <- jsonlite::toJSON(report_visual_theme(), auto_unbox = TRUE, null = 'null')
  runtime <- paste(readLines(file.path(assets, 'visualization_style.js'), warn = FALSE), collapse = '\n')
  exports <- paste(readLines(file.path(assets, 'graph_export.js'), warn = FALSE), collapse = '\n')
  css <- paste(readLines(file.path(assets, 'graph_export.css'), warn = FALSE), collapse = '\n')
  script <- paste0('function(el,x){window.reportVisualizationTheme=', theme_json, ';', runtime,
    'const css=document.createElement("style");css.id="report-visualization-style";css.textContent=',
    jsonlite::toJSON(css, auto_unbox = TRUE), ';document.head.appendChild(css);',
    'let main=el.closest("main");if(!main){main=document.createElement("main");const card=document.createElement("section"),heading=document.createElement("h2");heading.textContent="Methylation profile";el.before(main);main.appendChild(card);card.appendChild(heading);card.appendChild(el);}',
    exports, ';Plotly.react(el,el.data,el.layout,{responsive:true,displaylogo:false});}')
  htmlwidgets::onRender(widget, script)
}
