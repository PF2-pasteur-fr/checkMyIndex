library(shiny)

options(shiny.sanitize.errors = FALSE,   # to display informative error messages
        shiny.maxRequestSize = 5*1024^2) # limit size for the input file to upload (5Mo here)

function(input, output, session) {
  
  # reset input parameters when pressing the reset button
  observeEvent(input$reset, {
    shinyjs::reset("allParameters")
    # previous inputFile disappears but is still sent to the server
    # known issue: https://github.com/daattali/shinyjs/issues/104
    rv$inputFile <- NULL
    rv$inputFile2 <- NULL
    rv$testdata <- "none"
  })
  # automatically go to the first tab when pressing "reset" or providing any input file
  observeEvent(c(input$inputFile, input$inputFile2, input$testdata, input$reset), ignoreInit=TRUE, {
    updateTabsetPanel(session, "mainPanel", selected = "inputIndexes")
    shinyjs::hide("proposedSolution")
    shinyjs::hide("visualization")
  })
  # hide solution and heatmap when changing one of these parameters
  observeEvent(c(input$nbSamples, input$multiplexingRate, input$chemistry), ignoreInit=TRUE, {
    shinyjs::hide("proposedSolution")
    shinyjs::hide("visualization")
  })
  # piece of code to fix the input file reset problem (trick: pass it into a reactive value)
  # solution holds the computed solution (NULL until a search succeeds) and
  # solution.error holds the reason why the last search failed (NULL otherwise):
  # the two are mutually exclusive, so the outputs below can display a proper
  # formatted error message instead of swallowing errors
  rv <- reactiveValues(inputFile=NULL, inputFile2=NULL, testdata="none",
                       solution=NULL, solution.error=NULL)
  # popup when an uploaded index file is malformed: the message also stays
  # displayed once under the failing upload (see textIndex/textIndex2 below)
  # as long as that upload is the index source in use (a bundled test dataset
  # replaces it, so only the popup appears there). The popup fires on the
  # upload itself only, not when other inputs (e.g. the chemistry) later
  # re-run the reactives. The readIndexesFile call mirrors the reactives
  # below: keep both consistent
  alertIfMalformed <- function(file, label){
    result <- tryCatch({readIndexesFile(file, label=label); NULL},
                       error = function(e) e)
    if (!is.null(result)){
      # SweetAlert2 popup (orange warning icon), dismissed with OK or by
      # clicking outside; the plain-text message is rendered as-is
      shinyalert::shinyalert(title = "Invalid index file",
                             text = conditionMessage(result),
                             type = "warning",
                             showCancelButton = FALSE,
                             showConfirmButton = TRUE,
                             confirmButtonText = "OK",
                             closeOnClickOutside = TRUE,
                             timer = FALSE)
    }
    invisible(NULL)
  }
  observeEvent(input$inputFile, {
    rv$inputFile <- input$inputFile
    alertIfMalformed(input$inputFile$datapath, input$inputFile$name)
  })
  observeEvent(input$inputFile2, {
    rv$inputFile2 <- input$inputFile2
    alertIfMalformed(input$inputFile2$datapath, input$inputFile2$name)
  })
  observeEvent(input$testdata, {rv$testdata <- input$testdata})
  # get input files
  fileInput <- reactive({rv$inputFile})
  fileInput2 <- reactive({rv$inputFile2})
  testData <- reactive({rv$testdata})
  # tell UI if inputFiles are present
  output$inputFileProvided <- reactive({!is.null(rv$inputFile)})
  output$inputFile2Provided <- reactive({!is.null(rv$inputFile2)})
  output$testdataProvided <- reactive({rv$testdata != "none"})
  outputOptions(output, "inputFileProvided", suspendWhenHidden=FALSE)
  outputOptions(output, "inputFile2Provided", suspendWhenHidden=FALSE)
  outputOptions(output, "testdataProvided", suspendWhenHidden=FALSE)
  # run the search when pressing "search for a solution": store the solution or
  # the reason why the search failed (displayed as a formatted message on the
  # interface, never swallowed), then show the results panels
  observeEvent(input$go, {
    # invalidate the previous solution before searching
    rv$solution <- NULL
    rv$solution.error <- NULL
    shinyjs::hide("proposedSolution")
    shinyjs::hide("visualization")
    if (is.null(input$multiplexingRate) || (is.null(fileInput()) && is.null(fileInput2()) && testData()=="none")){
      # nothing to search yet: the panels will show the generic message
    } else{
      solution <- tryCatch({
        withProgress({
          index <- inputIndex()[, c("id", "sequence", "color")]
          index2 <- inputIndex2()[, c("id", "sequence", "color")]
          if (is.null(index2)){
            indexesList <- generateList()
            indexesList2 <- NULL
          } else{
            if (isTRUE(input$i7i5pairing)){
              # come back to a kind of single-indexing
              gg <- removeGGPairedIndexes(index, index2, input$chemistry)
              index <- gg$index
              index2 <- gg$index2
              names(index2) <- paste0(names(index2), "2")
              index <- cbind(index, index2)
              indexesList <- generateListPairedIndexes()
              index2 <- NULL
              indexesList2 <- NULL
            } else{
              indexesList <- generateList()
              indexesList2 <- generateList2()
            }
          }
          findSolution(indexesList = indexesList,
                       index = index,
                       indexesList2 = indexesList2,
                       index2 = index2,
                       nbSamples = as.numeric(input$nbSamples),
                       multiplexingRate = as.numeric(input$multiplexingRate),
                       unicityConstraint = ifelse(is.null(inputIndex2()), input$unicityConstraint, "none"),
                       nbMaxTrials = as.numeric(input$nbMaxTrials),
                       completeLane = isTRUE(input$completeLane),
                       selectCompIndexes = isTRUE(input$selectCompIndexes),
                       chemistry = input$chemistry,
                       i7i5pairing = isTRUE(input$i7i5pairing))
        }, message="R is looking for a solution...", max=0)
      }, error = function(e){
        # keep the reason of the failure: it is displayed as a formatted
        # message in the results panels, not as a raw error (fallback for
        # conditions carrying an empty message)
        msg <- conditionMessage(e)
        rv$solution.error <- if (nzchar(msg)) msg else "An unexpected error occurred."
        NULL
      })
      if (!is.null(solution)) rv$solution <- solution
    }
    shinyjs::show("proposedSolution")
    shinyjs::show("visualization")
    updateTabsetPanel(session, "mainPanel", selected = "proposedSolution")
  })
  
  # list of input indexes 1
  inputIndex <- reactive({
    if (testData() %in% c("simple", "dual")){
      file <- ifelse(testData() == "simple", "www/inputIndexesExample.txt", "www/index24-i7.txt")
      label <- basename(file)
    } else{
      if (!is.null(fileInput())) { file <- fileInput()$datapath; label <- fileInput()$name } else return(NULL)
    }
    index <- loadIndexFile(file, input$chemistry, label=label)
    index$score <- minMismatchScores(index$sequence)
    return(index)
  })
  output$indexUploaded <- reactive({!is.null(inputIndex())})
  outputOptions(output, "indexUploaded", suspendWhenHidden=FALSE)
  # common options of the three DT tables (i7, i5 and pairing)
  INDEX_DT_OPTIONS <- list(paging=FALSE, searching=FALSE, info=FALSE)
  output$inputIndex <- DT::renderDataTable({
    # on a malformed upload, the cause is displayed by textIndex above: render
    # an empty table instead of a raw red error box
    tryCatch({inputIndex()}, error = function(e) NULL)
    }, options=INDEX_DT_OPTIONS, rownames=FALSE)
  output$textIndex <- renderText({tryCatch(
    indexTableCaption(inputIndex(), "1 (i7)",
                      "No index file loaded yet, use the left panel to select an input file."),
  error = function(e) paste("Problem with the input indexes:", conditionMessage(e)))})
  
  # list of input indexes 2
  inputIndex2 <- reactive({
    if (testData() == "simple") return(NULL)
    if (testData() == "dual"){
      file2 <- "www/index24-i5.txt"
      label2 <- basename(file2)
    } else{
      if (!is.null(fileInput2())){
        if (is.null(inputIndex())) stop("Please load indexes 1 (i7) first.")
        file2 <- fileInput2()$datapath
        label2 <- fileInput2()$name
      } else{
        return(NULL)
      }
    }
    index2 <- loadIndexFile(file2, input$chemistry, label=label2)
    index2$score <- minMismatchScores(index2$sequence)
    return(index2)
  })
  output$indexUploaded2 <- reactive({!is.null(inputIndex2())})
  outputOptions(output, "indexUploaded2", suspendWhenHidden=FALSE)
  output$inputIndex2 <- DT::renderDataTable({
    # on a malformed upload, the cause is displayed by textIndex2 above: render
    # an empty table instead of a raw red error box
    tryCatch({inputIndex2()}, error = function(e) NULL)
    }, options=INDEX_DT_OPTIONS, rownames=FALSE)
  output$textIndex2 <- renderText({tryCatch(
    indexTableCaption(inputIndex2(), "2 (i5)", ""),
  error = function(e) paste("Problem with the input indexes:", conditionMessage(e)))})
  
  # i7 and i5 pairing
  output$i7i5sameLength <- reactive({
    !is.null(inputIndex()) && !is.null(inputIndex2()) && nrow(inputIndex())==nrow(inputIndex2())
  })
  outputOptions(output, "i7i5sameLength", suspendWhenHidden=FALSE)
  output$i7i5pairing <- renderUI({checkboxInput("i7i5pairing", "i7 and i5 indexes pairing (Illumina UDIs)", value=FALSE)})
  # the upload cause is already displayed once, under the failing upload
  # (textIndex/textIndex2): never repeat it under the pairing table
  output$textPairingTable <- renderText({tryCatch({
    index <- inputIndex()
    index2 <- inputIndex2()
    if (is.null(index) || is.null(index2) || !isTRUE(input$i7i5pairing)){
      ""
    } else{
      "The table below shows the pairing between the i7 and i5 input indexes."
    }
  }, error = function(e) "")})
  output$pairingTable <- DT::renderDataTable({
    # on a malformed upload, the cause is displayed once by textIndex or
    # textIndex2 above: render an empty table instead of a raw red error box
    tryCatch({
      index <- inputIndex()
      index2 <- inputIndex2()
      if (is.null(index) || is.null(index2) || !isTRUE(input$i7i5pairing)){
        NULL
      } else{
        out <- cbind(index[, 1:2], index2[, 1:2])
        names(out) <- paste(names(out), c("i7", "i7", "i5", "i5"), sep=".")
        out
      }
    }, error = function(e) NULL)
  }, options=INDEX_DT_OPTIONS, rownames=FALSE)
  
  # propose both the possible nb samples and multiplexing rates according to the input list of indexes
  output$nbSamples <- renderUI({
    index <- tryCatch({inputIndex()}, error = function(e) NULL)
    if (is.null(index)){
      return("")
    } else{
      nr <- ifelse(input$chemistry == "2", nrow(index[substr(index$sequence, 1, 2) != "GG",]), nrow(index))
      index2 <- tryCatch({inputIndex2()}, error = function(e) NULL)
      if (is.null(index2)){
        nbSamples <- nr
      } else{
        if (isTRUE(input$i7i5pairing)){
          nbSamples <- ifelse(input$chemistry == "2",
                              sum(substr(index$sequence, 1, 2) != "GG" & substr(index2$sequence, 1, 2) != "GG"),
                              nr)
        } else{
          nr2 <- ifelse(input$chemistry == "2", nrow(index2[substr(index2$sequence, 1, 2) != "GG",]), nrow(index2))
          nbSamples <- nr*nr2
        }
      }
      numericInput("nbSamples", label="Total number of samples in the experiment", value=nbSamples, min=2, step=1)
    }
  })
  output$multiplexingRate <- renderUI({
    index <- tryCatch({inputIndex()}, error = function(e) NULL)
    # hide the multiplexing rate input until the number of samples is a valid
    # integer greater than 1 (e.g. while the field is empty or being typed),
    # instead of raising an error in the UI
    nbSamples <- suppressWarnings(as.numeric(input$nbSamples))
    if (is.null(index) || length(nbSamples) != 1 || is.na(nbSamples) || nbSamples %% 1 != 0 || nbSamples <= 1){
      return("")
    } else{
      mr <- 1:nbSamples
      choices <- mr[sapply(mr, function(x) nbSamples %% x == 0)]
      nr <- ifelse(input$chemistry == "2", nrow(index[substr(index$sequence, 1, 2) != "GG",]), nrow(index))
      index2 <- tryCatch({inputIndex2()}, error = function(e) NULL)
      if (is.null(index2)){
        nr2 <- 1
      } else{
        nr2 <- ifelse(input$chemistry == "2", nrow(index2[substr(index2$sequence, 1, 2) != "GG",]), nrow(index2))
      }
      choices <- choices[choices <= nr*nr2]
      selectInput("multiplexingRate", label="Multiplexing rate (i.e. # of samples per pool)", 
                  choices=choices, selected=ifelse(input$chemistry == "2", choices[length(choices)], choices[2]))
    }
  })
  
  # generate list(s) of indexes
  generateList <- reactive({
    buildIndexCombos(inputIndex(), as.numeric(input$multiplexingRate),
                     isTRUE(input$completeLane), isTRUE(input$selectCompIndexes), input$chemistry)
  })
  generateList2 <- reactive({
    index2 <- inputIndex2()
    if (is.null(index2)){
      return(NULL)
    } else{
      return(buildIndexCombos(index2, as.numeric(input$multiplexingRate),
                              isTRUE(input$completeLane), isTRUE(input$selectCompIndexes), input$chemistry))
    }
  })
  generateListPairedIndexes <- reactive({
    index <- inputIndex()
    index2 <- inputIndex2()
    # defensive || (the original used &&): the only consumer below runs only
    # when the i7i5pairing checkbox is set, and that checkbox only exists in
    # a conditionalPanel shown when both indexes are loaded with the same
    # length (i7i5sameLength) — a single-NULL case is unreachable today
    if (is.null(index) || is.null(index2)){
      return(NULL)
    } else{
      gg <- removeGGPairedIndexes(index, index2, input$chemistry)
      index <- gg$index
      index2 <- gg$index2
      names(index2) <- paste0(names(index2), "2")
      index <- cbind(index[, c("id", "sequence", "color")], index2[, c("id2", "sequence2", "color2")])
      return(generateListOfIndexesCombinations(index = index,
                                               nbSamplesPerLane = as.numeric(input$multiplexingRate),
                                               completeLane = isTRUE(input$completeLane),
                                               selectCompIndexes = isTRUE(input$selectCompIndexes),
                                               chemistry = input$chemistry))
    }
  })
  
  # text describing the solution: normal text, or a formatted warning message
  # when the last search failed (instead of a raw error)
  output$textDescribingSolution <- renderUI({
    if (!is.null(rv$solution)){
      p(paste("Below is a solution for", as.numeric(input$nbSamples)/as.numeric(input$multiplexingRate),
              "pool(s) of", input$multiplexingRate, "samples using the parameters specified. The table contains
               one row per sample to be sequenced and several columns: pool/lane labels, index ids, index sequences,
               the corresponding colors according to the chosen Illumina chemistry and a score equal to the minimum
               number of mismatches with the other indexes of the pool/lane."))
    } else if (!is.null(rv$solution.error)){
      div(class="alert alert-warning", strong("No solution was found: "), rv$solution.error, br(),
          "Check the parameters and the input indexes, then press the \"Search for a solution\" button again.")
    } else{
      p("Please load indexes and set valid parameters, then press the \"Search for a solution\" button.")
    }
  })
  
  # access the solution stored by the "go" observer: NULL before the first
  # search (or while a search is running), the solution otherwise
  displaySolution <- reactive({ rv$solution })
  output$solution <- DT::renderDataTable({
    displaySolution()
  }, options=INDEX_DT_OPTIONS, rownames=FALSE)
  
  # text describing the heatmap: normal text, or the same formatted warning
  # message when the last search failed
  output$textDescribingHeatmap <- renderUI({
    if (!is.null(rv$solution)){
      p(paste0("The plot below allows to visualize the proposed solution. Samples (in rows) are grouped by pool/lane
               and each nucleotide of each index is displayed with a color according to the chosen Illumina chemistry. 
               One can thus quickly check whether each color is used at each position. Note that sample ids (from 1 to ",
               as.numeric(input$nbSamples), ") are printed on the left while index ids are printed on the right."))
    } else if (!is.null(rv$solution.error)){
      div(class="alert alert-warning", strong("No solution was found: "), rv$solution.error, br(),
          "Check the parameters and the input indexes, then press the \"Search for a solution\" button again.")
    } else{
      p("Please load indexes and set valid parameters, then press the \"Search for a solution\" button.")
    }
  })
  
  # plot of the solution
  output$heatmapindex <- renderPlot({plotSolutionHeatmap(displaySolution())}, res=90)
  output$heatmapindex2 <- renderUI({
    if (!is.null(displaySolution())){
      plotOutput("heatmapindex", width=900, height=220+20*as.numeric(input$nbSamples))
    }
  })
  
  # download the solution
  output$downloadData <- downloadHandler(
    filename = "chosenIndexes.txt",
    content = function(file) write.table(displaySolution(), file, col.names=TRUE, row.names=FALSE, sep="\t", quote=FALSE)
  )
  output$downloadButton <- renderUI({
    if (!is.null(displaySolution())) downloadButton("downloadData", "Download")
  })

}
