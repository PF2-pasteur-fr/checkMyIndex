library(shiny)
library(shinyjs)

# Bootstrap 5 theme (bslib): replaces the vendored bootstrap.min.css
# (Bootstrap 3, 2016). Custom rules live in www/styles.css
theme <- bslib::bs_theme(version = 5, bootswatch = "cosmo",
                         primary = "#3a6ea5") # muted steel blue (user feedback:
                                              # the Cosmo blue was too vivid)

shinyUI(fluidPage(theme = theme, title = "checkMyIndex", shinyjs::useShinyjs(),

                  tags$head(
                    tags$link(rel="icon", type="image/png", href="dna.png"),
                    tags$link(rel="stylesheet", type="text/css", href="styles.css")
                  ),

                  # header: colored banner with logo, application name and
                  # tagline (the version appears in the footer only)
                  div(class="app-header d-flex align-items-center gap-2 mb-3",
                      tags$img(src="dna.png", width="38", class="rounded", alt="DNA"),
                      tags$span(class="fw-bold fs-4", "checkMyIndex:"),
                      tags$span(class="app-tagline fw-bold fs-4 ms-3 d-none d-xl-inline",
                                "Search for a set of compatible indexes for your sequencing experiment")),

                  sidebarLayout(

                    # parameters
                    sidebarPanel(div(id="allParameters",

                      # 1. input indexes
                      div(class="param-section",
                          div(class="sec-title", tags$span(class="sec-num", "1"), "Index files"),
                          conditionalPanel(condition="!output.testdataProvided", {
                            tagList(
                              # the file-format hint became a hover tooltip on
                              # the widget (user feedback: save vertical space)
                              bslib::tooltip(fileInput("inputFile", label="Index 1 (i7) file", accept="text"),
                                             "Tab-delimited file, no header: index ids then sequences."),
                              uiOutput("uploadChip")
                            )
                          }),
                          conditionalPanel(condition="!output.testdataProvided", {
                            tagList(
                              fileInput("inputFile2", label="Index 2 (i5) file (optional, dual-indexing)", accept="text"),
                              uiOutput("uploadChip2")
                            )
                          }),
                          conditionalPanel(condition="!output.inputFileProvided & !output.inputFile2Provided", {
                            selectizeInput("testdata", label="Load test indexes",
                                           choices=c("None"="none",
                                                     "24 indexes 1 (i7)"="simple",
                                                     "6 indexes 1 (i7) and 4 indexes 2 (i5)"="dual"))
                          })),

                      # 2. chemistry
                      div(class="param-section",
                          div(class="sec-title", tags$span(class="sec-num", "2"), "Illumina chemistry"),
                          # helper texts are hover tooltips on their widget
                          # (user feedback: save vertical space)
                          bslib::tooltip(selectizeInput("chemistry", label=NULL,
                                                        choices=c("Four-channels (HiSeq & MiSeq)" = "4",
                                                                  "Two-channels (NovaSeq, NextSeq & MiniSeq)" = "2",
                                                                  "One-channel (iSeq 100)" = "1")),
                                         "The color encoding of the bases depends on the chemistry (see Help).")),

                      # 3. design
                      div(class="param-section",
                          div(class="sec-title", tags$span(class="sec-num", "3"), "Design"),
                          conditionalPanel(condition="output.i7i5sameLength", {uiOutput("i7i5pairing")}),
                          conditionalPanel(condition="output.indexUploaded", {uiOutput("nbSamples")}),
                          conditionalPanel(condition="output.indexUploaded", {uiOutput("multiplexingRate")})),

                      # 4. search options (shown directly, no collapsible panel)
                      div(class="param-section",
                          div(class="sec-title", tags$span(class="sec-num", "4"), "Search options"),
                          conditionalPanel(condition="!output.indexUploaded2",
                            selectInput("unicityConstraint", label="Constraint on the indexes (single-indexing only)",
                                        choices=c("None" = "none", "Use each combination only once" = "lane", "Use each index only once" = "index"),
                                        selected="none")),
                          conditionalPanel(condition="output.indexUploaded & !output.indexUploaded2",
                            checkboxInput("completeLane", "Directly look for a solution with the desired multiplexing rate", value=FALSE)),
                          conditionalPanel(condition="output.indexUploaded & !output.indexUploaded2",
                            checkboxInput("selectCompIndexes", "Select compatible indexes before looking for a solution", value=FALSE)),
                          bslib::tooltip(selectInput("nbMaxTrials", label="Maximum number of trials to find a solution", choices=10^(1:4)),
                                         "Increase if a solution is hard to find (longer search).")),

                      # go and reset buttons (single row, no surrounding box —
                      # user feedback); the primary look is applied on #go
                      # in www/styles.css (actionButton has no class argument)
                      div(class="cta-row d-flex gap-2",
                          actionButton("go", label="Search for a solution"),
                          actionButton("reset", "Reset parameters"))

                    )),

                    # output: the whole main panel (tab bar and every tab's
                    # content) sits in one soft-edged card — user feedback
                    mainPanel(
                      div(class="content-card",

                      tabsetPanel(id="mainPanel",
                        # 1st panel: input — an empty-state box before the
                        # first successful load; the i5 and pairing tables only
                        # appear when they have something to show
                        tabPanel("1. Input indexes",
                                 value="inputIndexes",
                                 conditionalPanel(condition="!output.indexUploaded && !output.inputFileProvided", {
                                   div(class="empty-state text-secondary",
                                       p("No index file loaded yet, use the left panel to select an input file."))
                                 }),
                                 conditionalPanel(condition="output.indexUploaded || output.inputFileProvided",
                                   textOutput("textIndex", container=tags$p),
                                   DT::dataTableOutput("inputIndex")),
                                 conditionalPanel(condition="output.inputFile2Provided || input.testdata == 'dual'",
                                   textOutput("textIndex2", container=tags$p),
                                   DT::dataTableOutput("inputIndex2")),
                                 conditionalPanel(condition="output.i7i5sameLength && input.i7i5pairing",
                                   textOutput("textPairingTable", container=tags$p),
                                   DT::dataTableOutput("pairingTable"))),

                        # 2nd panel: results
                        tabPanel("2. Proposed flowcell design",
                                 value="proposedSolution",
                                 div(id="resultsPlaceholderDesign", class="empty-state text-secondary",
                                     p("Load indexes, set the parameters and press the \"Search for a solution\" button.")),
                                 shinyjs::hidden(div(
                                   id="proposedSolution",
                                   uiOutput("textDescribingSolution"),
                                   DT::dataTableOutput("solution"),
                                   br(),
                                   uiOutput("downloadButton")
                                 ))),

                        # 3rd panel: plot results
                        tabPanel("3. Visualization of the design",
                                 div(id="resultsPlaceholderViz", class="empty-state text-secondary",
                                     p("Load indexes, set the parameters and press the \"Search for a solution\" button.")),
                                 shinyjs::hidden(div(
                                   id="visualization",
                                   uiOutput("textDescribingHeatmap"),
                                   uiOutput("heatmapindex2")
                                 ))),

                        # 4th panel: help (all sections displayed directly, no
                        # collapsible panels — user preference; wrapped in
                        # .help-body for a smaller type scale)
                        tabPanel("Help",

                                 div(class="help-body",
                                 h3("Input indexes file(s)"),
                                 p("The user must provide its available indexes as two-column tab-delimited text file(s) without header: index ids are in the first column
                                    and corresponding sequences in the second. An example of such a file is available into the GitHub repository and also ",
                                   a("here", href="inputIndexesExample.txt", target="_blank", download="inputIndexesExample.txt")," to test the application.
                                    Note that for dual-indexing sequencing experiments the first file corresponds to indexes 1 (i7) and the second file to indexes 2 (i5).
                                    Example files for dual-indexing are available ",
                                   a("here", href="index24-i7.txt", target="_blank", download="index24-i7.txt"), " (index 1) and ",
                                   a("here", href="index24-i5.txt", target="_blank", download="index24-i5.txt"), " (index 2)."),

                                 h3("How the algorithm works"),
                                 p("There can be many combinations of indexes to check according to the number of input indexes and the multiplexing rate. Thus, testing for
                                     the compatibility of all the combinations may be long or even impossible. The trick is to find a partial solution with the desired number
                                     of pools/lanes but with fewer samples than asked and then to complete each pool/lane with some of the remaining indexes to reach the desired
                                     multiplexing rate. Indeed, adding indexes to a combination of compatible indexes will give a compatible combination for sure. Briefly, a lower
                                     number of samples per pool/lane generates a lower number of combinations to test and thus makes the research of a partial solution very fast.
                                     Adding some indexes to complete each pool/lane is fast too and gives the final solution."),
                                 p("Unfortunately, the research of a final solution might become impossible as the astuteness reduces the number of combinations of indexes.
                                     In such a case, one can look for a solution using directly the desired multiplexing rate (see parameters), the only risk is to increase
                                     the computational time."),

                                 h3("Parameters"),
                                 p(strong("Illumina chemistry"), "can be either four-channels (HiSeq & MiSeq), two-channels (NovaSeq, NextSeq & MiniSeq) or one-channel (iSeq 100).
                                    With the four-channel chemistry, a red laser detects A/C bases and a green laser detects G/T bases and the indexes are compatible if there is at
                                    least one red light and one green light at each position. With the two-channel chemistry, G bases have no color, A bases are orange, C bases are
                                    red and T bases are green and indexes are compatible if there is at least one color at each position. Note that indexes starting with GG are not
                                    compatible with the two-channel chemistry. With the one-channel chemistry, compatibility cannot be defined with colors and indexes are compatible
                                    if there is at least one A or C or T base at each position. Please refer to the Illumina documentation for more detailed information on the different
                                    chemistries."),
                                 p(strong("Total number of samples"), "in your experiment (can be greater than the number of available indexes)."),
                                 p(strong("Multiplexing rate"), "i.e. number of samples per pool/lane (only divisors of the total number of samples are proposed)."),
                                 p(strong("i7 and i5 pairing"), "(only for dual-indexing) is proposed if there are as many i5 as i7 indexes to deal with Illumina Unique Dual-Indexes (UDI).
                                    Note that the pairing is done using the order of the indexes in the input files."),
                                 p(strong("Constraint on the indexes"), "(only for single-indexing) to avoid having two samples or two pools/lanes with the same index(es)."),
                                 p(strong("Directly look for a solution with the desired multiplexing rate"), "(only for single-indexing) instead of looking for a partial solution
                                            with a few samples per pool/lane and then add some of the remaining indexes to reach the desired multiplexing rate."),
                                 p(strong("Select compatible indexes"), "(only for single-indexing) before looking for a (partial) solution can take some time but then speed up the algorithm."),
                                 p(strong("Maximum number of trials"), "can be increased if a solution is difficult to find with the parameters chosen."),

                                 h3("About"),
                                 p("This application has been developed at the Biomics pole of the Institut Pasteur by Hugo Varet and an ", a("Application Note", href="https://doi.org/10.1093/bioinformatics/bty706"),
                                   "describing it has been published in 2018 in Bioinformatics. Feel free to send an e-mail to", a("hugo.varet@pasteur.fr", href="mailto:hugo.varet@pasteur.fr"), "for any suggestion or bug report."),
                                 p("Source code and instructions to run it locally are available on the", a("GitHub", href="https://github.com/PF2-pasteur-fr/checkMyIndex"), "repository.
                                    Please note that checkMyIndex is provided without any guarantees as to its accuracy."),

                                 h3("Version"),
                                 p(paste0("This website executes checkMyIndex version ", checkMyIndexVersion, ".")),
                                 div(img(src="logo_c3bi_citech.jpg", width=300), style="text-align: center;")))

                      )
                      )
                    )
                  ),

                  # footer: fixed colored band always visible at the bottom
                  div(class="app-footer",
                      paste0("checkMyIndex v", checkMyIndexVersion, " - Biomics pole, Institut Pasteur - "),
                      a("GitHub", href="https://github.com/PF2-pasteur-fr/checkMyIndex"))
                  ))
