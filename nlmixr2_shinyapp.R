rm(list=ls())


library(shiny)
library(DT)
library(rxode2)
library(nlmixr2)
library(ggplot2)
library(plotly)
library(dplyr)
library(tidyverse)
library(tibble)
library(gridExtra)
library(xpose.nlmixr2)

set.seed(42)

get_base_pk_model <- function(model_type) {
  switch(model_type,
         "PK_one" = list(
           compartments = c("depot(0) = 0", "centr(0) = 0"),
           differential_equations = c(
             "d/dt(depot) = -KA * depot",
             "d/dt(centr) = KA * depot - (CL/VC) * centr"
           ),
           parameters = c("CL", "VC", "KA"),
           concentration = "Cp = log(centr / VC)"
         ),
         
         "PK_two" = list(
           compartments = c("depot(0) = 0", "centr(0) = 0", "peri(0) = 0"),
           differential_equations = c(
             "d/dt(depot) = -KA * depot",
             "d/dt(centr) = KA * depot - (CL/VC) * centr - (Q/VC) * centr + (Q/VP) * peri",
             "d/dt(peri) = (Q/VC) * centr - (Q/VP) * peri"
           ),
           parameters = c("CL", "VC", "KA", "VP", "Q"),
           concentration = "Cp = log(centr / VC)"
         ),
         
         "PK_three" = list(
           compartments = c("depot(0) = 0", "centr(0) = 0", "peri(0) = 0", "peri2(0) = 0"),
           differential_equations = c(
             "d/dt(depot) = -KA * depot",
             "d/dt(centr) = KA * depot - (CL/VC) * centr - (Q/VC) * centr + (Q/VP) * peri - (Q2/VC) * centr + (Q2/VP2) * peri2",
             "d/dt(peri) = (Q/VC) * centr - (Q/VP) * peri",
             "d/dt(peri2) = (Q2/VC) * centr - (Q2/VP2) * peri2"
           ),
           parameters = c("CL", "VC", "KA", "VP", "Q", "VP2", "Q2"),
           concentration = "Cp = log(centr / VC)"
         )
  )
}

#get parameters to model
get_parameter_info <- function(input, param_name) {
  list(
    value = input[[param_name]],
    mode = input[[paste0(param_name, "_mode")]],
    eta_include = input[[paste0(param_name, "_eta_include")]],
    eta_value = input[[paste0(param_name, "_eta")]]
  )
}

#input parameters
parameter_input <- function(id, label, value, min, max, step = NULL) {
  if(is.null(step)) {
    step <- (max - min) / 100  
  }
  
  fluidRow(
    column(4, numericInput(id, label, value = value, min = min, max = max, step = step)),
    column(2, selectInput(paste0(id, "_mode"), NULL, choices = c("Fit", "Fixed"), selected = "Fit")),
    column(3, numericInput(paste0(id, "_eta"), "Eta Value:", value = 1.5, min = 0.1, max = 5, step = 0.01)),
    column(3, checkboxInput(paste0(id, "_eta_include"), "Include Eta", value = TRUE))
  )
}

# Define UI for application
ui <- fluidPage(
  
  titlePanel("nlmixr2 PK Modeling Application"),
  
  sidebarLayout(
    sidebarPanel(
      
      tags$h4('Data and Model selection'),
      fileInput('data_file_input', 'csv document'),
      checkboxInput("log_transform_dv", "Transform DV to log scale", value = FALSE),
      actionButton("load_data_button", "load data", icon = icon("database")),
      hr(),
      
      tags$h4('PK structure'),
      radioButtons('pk_model', 'Select the structure type', 
                   list(
                     '1-compartment model' = 'PK_one',
                     '2-compartment model' = 'PK_two', 
                     '3-compartment model' = 'PK_three'),
                   ''),
      hr(),
      
      tags$h4('Error model'),
      radioButtons('error_model', 'Select Error Model:', 
                   list(
                     'Additive' = 'additive',
                     'Proportional' = 'proportional',
                     'Combined (Add + Prop)' = 'combined'),
                   ''),
      
      conditionalPanel(
        condition = "input.error_model == 'additive' || input.error_model == 'combined'",
        numericInput("add_error_init", "Additive Error:", value = 0.2, min = 0.001, step = 0.01)
      ),
      
      conditionalPanel(
        condition = "input.error_model == 'proportional' || input.error_model == 'combined'",
        numericInput("prop_error_init", "Proportional Error:", value = 0.2, min = 0.001, step = 0.01)
      ),
      hr(),
      
      tags$h4('Initial parameters (log scale):'),
      
      parameter_input('CL', 'CL:', value = 100, min = 1, max = 500),
      parameter_input('VC', 'VC:', value = 500, min = 10, max = 2000),
      parameter_input('KA', 'KA:', value = 0.3, min = 0.01, max = 10),
      
      conditionalPanel(
        condition = "input.pk_model == 'PK_two' || input.pk_model == 'PK_three'",
        parameter_input('VP', 'VP:', value = 200, min = 10, max = 2000),
        parameter_input('Q', 'Q:', value = 50, min = 0.1, max = 500)
      ),
      
      conditionalPanel(
        condition = "input.pk_model == 'PK_three'",
        parameter_input('VP2', 'VP2:', value = 100, min = 10, max = 3000),
        parameter_input('Q2', 'Q2:', value = 50, min = 0.1, max = 500)
      ),
      hr(),
      
      tags$h4('Covariate selection'),
      uiOutput("covariate_selection"),  
      uiOutput("covariate_effects"),
      hr(),
      
      tags$h4("execute"),
      actionButton("run_nlmixr", "run nlmixr2 model", icon = icon("play"), class = "btn-primary"),
      hr(),
      
      tags$h4("download results"),
      downloadButton("download_all_results_zip", "Download All Results (ZIP)", class = "btn-success", icon = icon("file-archive"))

    ),
    
    mainPanel(
      width = 8,
      tabsetPanel(
        id = 'results',
        
        tabPanel("Data Preview", 
                 tags$h4("Dataset Preview"), 
                 verbatimTextOutput("covariate_list"),
                 
                 tags$h5("Data Table"),
                 DT::dataTableOutput("data_preview"),
                 
                 hr(),
                 
                 tags$h5("PK Profile"),
                 plotlyOutput("pk_profile_plot", height = "500px")
        ),
        
        tabPanel("Model Results", 
                 tags$h4("nlmixr2 Fitting Summary"),
                 verbatimTextOutput("model_summary"),
                 hr(),
                 
                 tags$h4("Population Parameters"),
                 fluidRow(column(6, tags$h5("Fixed Effects (Typical Values)"), 
                          DT::dataTableOutput("parameter_estimates"))),
                 hr(),
                 fluidRow(column(6, tags$h5("Random Effects (Between-Subject Variability)"), 
                                 DT::dataTableOutput("random_effects"))),
                 hr(),
                 fluidRow(column(6, tags$h5("obJDF (object function)"), 
                                 DT::dataTableOutput("obJDF")))
        ),                   
        
        tabPanel("Diagnostic Plots", 
                 tags$h4("Goodness of Fit Plots"),
                 fluidRow(
                   column(6, 
                          tags$h5("Population Prediction vs Observed"),
                          plotOutput("Plotpop", height = "400px")
                   ),
                   column(6, 
                          tags$h5("Individual Prediction vs Observed"),
                          plotOutput("Plotin", height = "400px")
                   )
                 ),
                 hr(),
                 fluidRow(
                   column(6, 
                          tags$h5("CWRES vs Population Prediction"),
                          plotOutput("PlotPRCwres", height = "400px")
                   ),
                   column(6, 
                          tags$h5("CWRES vs Time"),
                          plotOutput("PlotTCWRES", height = "400px")
                   )
                 ),
                 hr(),
                 tags$h5("Model Fitting Summary"),
                 verbatimTextOutput("r_squared_summary")
        ),
        
        tabPanel("Individual Plots",
                 tags$h4("Individual PK Profiles"),
                 plotOutput("Trace", height = "600px"),
                 hr(),
                 tags$p("Individual predictions overlaid with observations"),
                 plotOutput("individual_plots", height = "800px")
        ),
        
        #code detail
        tabPanel("Model Code", 
                 tags$h4("Generated nlmixr2 Model Code"),
                 tags$p("This is the R code that will be used for model fitting:"),
                 verbatimTextOutput("display_model_code")
        )
      )
    )
  )
)

server <- function(input, output, session) {
  
  values <- reactiveValues(
    data = NULL,
    covariates = NULL,
    fit_result = NULL,
    selected_covariates = list(),
    is_fitting = FALSE 
  )
  
  #load dataset
  observeEvent(input$load_data_button, {

    inFile = input$data_file_input

    req(inFile) 

    tryCatch({
      data <- read.csv(inFile$datapath, stringsAsFactors = FALSE)

      # data cleaning
      data$ID <- as.character(data$ID)
      data$TIME <- as.numeric(as.character(data$TIME))
      data$DV <- suppressWarnings(as.numeric(as.character(data$DV)))

      # Log transform DV if requested
      if(input$log_transform_dv && "DV" %in% names(data)) {
        data$DV[data$EVID == 0] <- log(data$DV[data$EVID == 0])
      }

      values$data <- data

      # Extract potential covariates
      standard_cols <- c("ID", "TIME", "DV", "AMT", "EVID", "CMT", "RATE", "SS", "II", "ADDL")
      potential_covs <- setdiff(names(data), standard_cols)
      values$covariates <- potential_covs

      showNotification("Data loaded successfully!", type = "default")

    }, error = function(e) {
      showNotification(paste("Error loading data:", e$message), type = "error")
    })
  })

  # Data preview
  output$data_preview <- DT::renderDataTable({
    req(values$data)
    
    display_data <- values$data
    
    if("DV" %in% names(display_data)) {
      display_data$DV <- round(display_data$DV, 2)
    }
    
    if("RATE" %in% names(display_data)) {
      display_data$RATE <- round(display_data$RATE, 2)
    }
    
    DT::datatable(display_data,
                  options = list(scrollX = TRUE, pageLength = 10)) 
  })

  #data profile
  output$pk_profile_plot <- renderPlotly({
    req(values$data)

    obs_data <- values$data[values$data$EVID == 0, ]

    if(input$log_transform_dv && "DV" %in% names(obs_data)) {
      obs_data$DV_plot <- exp(obs_data$DV)  
      y_label <- "Concentration (log-transformed data, µg/L)"
    } else {
      obs_data$DV_plot <- obs_data$DV
      y_label <- "Concentration (µg/L)"
    }

    obs_data <- obs_data[!is.na(obs_data$DV_plot) & obs_data$DV_plot > 0, ]
    obs_data$ID <- factor(obs_data$ID, levels = sort(as.numeric(unique(obs_data$ID))))

    time_min <- min(obs_data$TIME, na.rm = TRUE)
    time_max <- max(obs_data$TIME, na.rm = TRUE)

    x_breaks <- seq(
      from = floor(time_min / 12) * 12,
      to = ceiling(time_max / 12) * 12,
      by = 12
    )

    x_minor_breaks <- seq(
      from = floor(time_min / 6) * 6,
      to = ceiling(time_max / 6) * 6,
      by = 6
    )

    y_snap <- c(0.1, 1, 10, 20, 30, 40, 50, 100, 200, 500, 1000)
    max_y <- max(obs_data$DV_plot, na.rm = TRUE)
    y_upper <- y_snap[which(y_snap >= max_y)[1]]
    dynamic_y_breaks <- y_snap[y_snap <= y_upper]
    dynamic_y_breaks <- unique(c(0.01, dynamic_y_breaks))

    y_min <- min(dynamic_y_breaks)
    y_max <- max(dynamic_y_breaks)

    minor_breaks_list <- c()

    if(y_min <= 0.01 && y_max >= 0.01) {
      minor_breaks_list <- c(minor_breaks_list, 0.01 * seq(1, 9, 1))
    }

    if(y_min <= 0.1 && y_max >= 0.1) {
      minor_breaks_list <- c(minor_breaks_list, 0.1 * seq(1, 9, 1))
    }

    if(y_min <= 1 && y_max >= 1) {
      minor_breaks_list <- c(minor_breaks_list, seq(1, 1000, 1))
    }

    minor_y_breaks <- minor_breaks_list[minor_breaks_list >= y_min & minor_breaks_list <= y_max]
    minor_y_breaks <- minor_y_breaks[!minor_y_breaks %in% dynamic_y_breaks]

    unique_ids <- sort(as.numeric(unique(obs_data$ID)))
    n_ids <- length(unique_ids)
    colors <- rainbow(n_ids)
    names(colors) <- unique_ids

    p <- plot_ly()

    p <- p %>%
      add_segments(
        x = min(x_breaks), xend = max(x_breaks),
        y = minor_y_breaks, yend = minor_y_breaks,
        line = list(
          color = 'rgba(128,128,128,0.2)',
          width = 0.5
        ),
        showlegend = FALSE,
        hoverinfo = 'skip'
      )

    obs_data_split <- split(obs_data, obs_data$ID)

    for(id_val in names(obs_data_split)) {
      id_data <- obs_data_split[[id_val]]
      id_num <- as.numeric(id_val)
      color_index <- which(unique_ids == id_num)

      p <- p %>%
        add_trace(
          data = id_data,
          x = ~TIME,
          y = ~DV_plot,
          type = 'scatter',
          mode = 'markers+lines',
          name = paste('ID', id_val),
          marker = list(
            size = 8,
            color = colors[color_index],
            symbol = 'circle',
            line = list(width = 1, color = 'white')
          ),
          line = list(
            color = colors[color_index],
            width = 2
          ),
          hovertemplate = paste(
            "<b>ID:", id_val, "</b><br>",
            "Time: %{x} h<br>",
            "Concentration: %{y:.2f} µg/L<br>",
            "<extra></extra>"
          )
        )
    }

    p <- p %>%
      layout(
        title = list(
          text = "PK Profile",
          font = list(size = 16)
        ),
        xaxis = list(
          title = list(text = "Time (h)", font = list(size = 14)),
          tickmode = "array",
          tickvals = x_breaks,
          ticktext = paste0(x_breaks, "h"),
          range = c(min(x_breaks), max(x_breaks)),
          showgrid = TRUE,
          gridcolor = 'rgba(128,128,128,0.4)',
          gridwidth = 1,
          minor = list(
            tickmode = "array",
            tickvals = x_minor_breaks,
            showgrid = TRUE,
            gridcolor = 'rgba(128,128,128,0.2)',
            gridwidth = 0.5
          ),
          zeroline = FALSE,
          showline = TRUE,
          linecolor = 'black',
          linewidth = 1
        ),
        yaxis = list(
          title = list(text = y_label, font = list(size = 14)),
          type = 'log',
          tickmode = "array",
          tickvals = dynamic_y_breaks,
          ticktext = sprintf("%.2f", dynamic_y_breaks),
          range = c(log10(min(dynamic_y_breaks)), log10(max(dynamic_y_breaks))),
          showgrid = TRUE,
          gridcolor = 'rgba(128,128,128,0.4)',
          gridwidth = 1,
          zeroline = FALSE,
          showline = TRUE,
          linecolor = 'black',
          linewidth = 1
        ),
        width = 600,
        height = 500,
        plot_bgcolor = 'white',
        paper_bgcolor = 'white',
        margin = list(l = 80, r = 120, t = 60, b = 60),
        showlegend = TRUE,
        legend = list(
          orientation = "v",
          x = 1.02,
          y = 0.5,
          xanchor = "left",
          yanchor = "middle",
          bgcolor = 'rgba(255,255,255,0.9)',
          bordercolor = 'rgba(0,0,0,0.3)',
          borderwidth = 1,
          font = list(size = 12)
        )
      ) %>%
      config(
        displayModeBar = TRUE,
        modeBarButtonsToRemove = c('lasso2d', 'select2d', 'toggleSpikelines'),
        displaylogo = FALSE,
        toImageButtonOptions = list(
          format = 'png',
          filename = 'PK_Profile',
          height = 500,
          width = 600,
          scale = 2
        )
      )

    return(p)
  })

  # covariate list
  output$covariate_list <- renderText({
    req(values$covariates)

    if(length(values$covariates) > 0) {
      paste("Available covariates:", paste(values$covariates, collapse = ", "))
    } else {
      "No covariates found in the dataset."
    }
  })

  #select covariate
  output$covariate_selection <- renderUI({
    req(values$covariates)

    if(length(values$covariates) > 0) {
      checkboxGroupInput("selected_covariates",
                         "Select Covariates to Include:",
                         choices = values$covariates,
                         selected = NULL)
    } else {
      p("No covariates available for selection.")
    }
  })

  #Covariate effects
  output$covariate_effects <- renderUI({
    req(input$selected_covariates)

    if(length(input$selected_covariates) > 0) {
      param_choices <- switch(input$pk_model,
                              "PK_one" = c("CL", "VC", "KA"),
                              "PK_two" = c("CL", "VC", "KA", "VP", "Q"),
                              "PK_three" = c("CL", "VC", "KA", "VP", "Q", "VP2", "Q2")
      )

      lapply(input$selected_covariates, function(cov) {
        div(
          h5(paste("Covariate:", cov)),

          lapply(param_choices, function(param) {
            include_id <- paste0("cov_", cov, "_", param, "_include")
            effect_id <- paste0("cov_", cov, "_", param, "_effect")

            fluidRow(
              column(4,
                     tags$p(paste("Effect on", param, ":"), style = "margin-top: 7px; font-weight: bold;")
              ),
              column(4,
                     checkboxInput(include_id,
                                   "Include",
                                   value = FALSE)
              ),
              column(4,
                     conditionalPanel(
                       condition = paste0("input.", include_id),
                       numericInput(effect_id,
                                    "Coefficient:",
                                    value = 0,
                                    step = 0.01,
                                    width = "100%")
                     )
                )
              )
          }),
          hr()
        )
      })
    }
  })

  #generate model
  generate_model_code <- function(input_list) {
    
    pk_model <- input_list$pk_model
    
    error_model <- input_list$error_model
    
    log_transform_dv <- input_list$log_transform_dv
    
    selected_covariates <- input_list$selected_covariates
    
    add_error_init <- input_list$add_error_init
    
    prop_error_init <- input_list$prop_error_init
    
    # Get base PK model structure
    base_model <- get_base_pk_model(pk_model)

    # Start building the model
    code <- "nlmixr_model <- function() {\n"
    code <- paste0(code, "  ini({\n")

    # Add theta parameters for fitted parameters only
    for(param in base_model$parameters) {
      
      param_value <- input_list[[param]]
      
      param_mode <- input_list[[paste0(param, "_mode")]]
      
      if(!is.null(param_mode) && param_mode == "Fit") {
        
        code <- paste0(code, "    T", param, " = log(", round(param_value, 2), ")\n")
      }
    }

    # Add covariate effects
    if(!is.null(selected_covariates)) {
      
      for(cov in selected_covariates) {
        
        for(param in base_model$parameters) {
          
          include_key <- paste0("cov_", cov, "_", param, "_include")
          
          effect_key <- paste0("cov_", cov, "_", param, "_effect")

          if(!is.null(input_list[[include_key]]) && input_list[[include_key]]) {
            
            effect_val <- input_list[[effect_key]]

            if(!is.null(effect_val) && effect_val != 0) {
              
              code <- paste0(code, "    ", cov, "_", param, "_eff = ", round(effect_val, 2), "\n")
            }
          }
        }
      }
    }

    #random effect
    for(param in base_model$parameters) {
      
      param_mode <- input_list[[paste0(param, "_mode")]]
      
      param_eta_include <- input_list[[paste0(param, "_eta_include")]]
      
      param_eta_value <- input_list[[paste0(param, "_eta")]]
      
      if(!is.null(param_mode) && param_mode == "Fit" && !is.null(param_eta_include) && param_eta_include) {
        
        code <- paste0(code, "    eta.", param, " ~ ", round(param_eta_value, 2), "\n")
      }
    }

    #residual error
    if(error_model %in% c("additive", "combined")) {
      
      code <- paste0(code, "    add.sd = ", round(add_error_init, 2), "\n")
    }
    if(error_model %in% c("proportional", "combined")) {
      
      code <- paste0(code, "    prop.sd = ", round(prop_error_init, 2), "\n")
    }

    #ini final
    code <- paste0(code, "  })\n\n")

    #model module
    code <- paste0(code, "  model({\n")

    for(param in base_model$parameters) {
      
      param_value <- input_list[[param]]
      
      param_mode <- input_list[[paste0(param, "_mode")]]
      
      param_eta_include <- input_list[[paste0(param, "_eta_include")]]
      
      #add cov on fit paramters
      if(!is.null(param_mode) && param_mode == "Fit") {
        
        code <- paste0(code, "    ", param, " = exp(T", param)

        if(!is.null(param_eta_include) && param_eta_include) {
          
          code <- paste0(code, " + eta.", param)
        }

        if(!is.null(selected_covariates)) {
          
          for(cov in selected_covariates) {
            
            include_key <- paste0("cov_", cov, "_", param, "_include")

            if(!is.null(input_list[[include_key]]) && input_list[[include_key]]) {
              
              code <- paste0(code, ") * exp(", cov, "_", param, "_eff * ", cov)
            }
          }
        }

        code <- paste0(code, ")\n")

      } else {
        code <- paste0(code, "    ", param, " = ", round(param_value, 2))

        #add cov on fixed parameters
        if(!is.null(selected_covariates)) {
          
          for(cov in selected_covariates) {
            
            include_key <- paste0("cov_", cov, "_", param, "_include")

            if(!is.null(input_list[[include_key]]) && input_list[[include_key]]) {
              
              code <- paste0(code, " * exp(", cov, "_", param, "_eff * ", cov, ")")
            }
          }
        }
        code <- paste0(code, "\n")
      }
    }

    #initial value
    code <- paste0(code, "    \n    # initial value\n")

    for(CMPT in base_model$compartments) {
      code <- paste0(code, "    ", CMPT, "\n")
    }

    #differential equations
    code <- paste0(code, "    \n    # differential equations\n")

    for(eq in base_model$differential_equations) {
      code <- paste0(code, "    ", eq, "\n")
    }

    #compute concentration
    code <- paste0(code, "    \n    # Cp\n")
    code <- paste0(code, "    ", base_model$concentration, "\n")

    #residual error
    code <- paste0(code, "    \n    # residual error\n")

    if(error_model == "additive") {
      
      code <- paste0(code, "    Cp ~ add(add.sd)\n")
      
    } else if(error_model == "proportional") {
      
      code <- paste0(code, "    Cp ~ prop(prop.sd)\n")
      
    } else if(error_model == "combined") {
      
      code <- paste0(code, "    Cp ~ add(add.sd) + prop(prop.sd)\n")
    }

    code <- paste0(code, "  })\n")
    
    code <- paste0(code, "}")

    return(code)
  }

  # Display model code
  output$display_model_code <- renderText({
    tryCatch({
      current_inputs <- list(
        
        pk_model = input$pk_model,
        
        error_model = input$error_model,
        
        log_transform_dv = input$log_transform_dv,
        
        selected_covariates = input$selected_covariates,
        
        add_error_init = input$add_error_init,
        
        prop_error_init = input$prop_error_init
      )

      #parameters
      base_model <- get_base_pk_model(input$pk_model)

      for(param in base_model$parameters) {
        
        current_inputs[[param]] <- input[[param]]
        
        current_inputs[[paste0(param, "_mode")]] <- input[[paste0(param, "_mode")]]
        
        current_inputs[[paste0(param, "_eta_include")]] <- input[[paste0(param, "_eta_include")]]
        
        current_inputs[[paste0(param, "_eta")]] <- input[[paste0(param, "_eta")]]
      }

      #covariates
      if(!is.null(input$selected_covariates) && length(input$selected_covariates) > 0) {
        
        for(cov in input$selected_covariates) {
          
          for(param in base_model$parameters) {
            
            include_key <- paste0("cov_", cov, "_", param, "_include")
            
            effect_key <- paste0("cov_", cov, "_", param, "_effect")

            current_inputs[[include_key]] <- input[[include_key]]
            
            current_inputs[[effect_key]] <- input[[effect_key]]
          }
        }
      }

      model_code <- generate_model_code(current_inputs)

      if(is.null(model_code) || model_code == "") {
        
        return("Failed to generate model code")
      }

      return(model_code)

    }, error = function(e) {
      
      return(paste("Error generating model code:", e$message))
    })
  })
  
  #run nlmixr2
  observeEvent(input$run_nlmixr, {

    req(values$data)
    
    #clear old model which may affect the model result
    if(exists("nlmixr_model", envir = .GlobalEnv)) {
      rm("nlmixr_model", envir = .GlobalEnv)
    }
    
    #avoid repeated submit
    if (!is.null(values$is_fitting) && values$is_fitting) {
      showNotification("fitting...", type = "warning")
      return()
    }
    
    values$is_fitting <- TRUE
    
    on.exit({values$is_fitting <- FALSE
             gc()  #clear memory
    })
    
    fitting_notif <- showNotification(
      'executing nlmixr2...',
      type = "message", 
      duration = NULL
    )
    
    tryCatch({
      
      #input value
      current_inputs <- list(
        pk_model = input$pk_model,
        error_model = input$error_model,
        log_transform_dv = input$log_transform_dv,
        selected_covariates = input$selected_covariates,
        add_error_init = input$add_error_init,
        prop_error_init = input$prop_error_init
      )
      
      #parameter related value
      base_model <- get_base_pk_model(input$pk_model)
      
      for(param in base_model$parameters) {
        current_inputs[[param]] <- input[[param]]
        
        current_inputs[[paste0(param, "_mode")]] <- input[[paste0(param, "_mode")]]
        
        current_inputs[[paste0(param, "_eta_include")]] <- input[[paste0(param, "_eta_include")]]
        
        current_inputs[[paste0(param, "_eta")]] <- input[[paste0(param, "_eta")]]
      }
      
      #covariate related input
      if(!is.null(input$selected_covariates)) {
        
        for(cov in input$selected_covariates) {
          
          for(param in base_model$parameters) {
            
            include_key <- paste0("cov_", cov, "_", param, "_include")
            
            effect_key <- paste0("cov_", cov, "_", param, "_effect")
            
            current_inputs[[include_key]] <- input[[include_key]]
            
            current_inputs[[effect_key]] <- input[[effect_key]]
          }
        }
      }
      
      #generate model code
      model_code_text <- generate_model_code(current_inputs)

      #generate model function
      eval(parse(text = model_code_text))

      #data
      fit_data <- values$data

      #clean data
      fit_data$ID <- as.integer(fit_data$ID)
      
      fit_data$TIME <- as.numeric(fit_data$TIME)
      
      fit_data$DV <- as.numeric(fit_data$DV)
      
      fit_data$AMT <- as.numeric(fit_data$AMT)
      
      fit_data$EVID <- as.integer(fit_data$EVID)

      #remove NA observed data
      fit_data <- fit_data[!(fit_data$EVID == 0 & is.na(fit_data$DV)), ]
      
      #execute model
      showNotification("Starting nlmixr2 SAEM fitting...",
                       type = "message", duration = 5, id = "fitting_progress")

      #fit model
      fit <- tryCatch({
        nlmixr2(
          object = nlmixr_model,
          data = fit_data,
          est = "saem",
          control = saemControl(nBurn = 300, nEm = 500, print = 10, seed = 42),
          rxControl = rxControl(nCores = 1,
                                atol = 1e-3,
                                rtol = 1e-3,
                                printTime = TRUE)
        )
      }, error = function(e) {
        stop("fit fail: ", e$message)
      })
      
      #check fitting process
      if(is.null(fit)) {
        stop("nlmixr2 fitting failed: fit object is NULL")
      }

      # extract model result
      fit <- addCwres(fit)

      param_estimates <- as.data.frame(fit$parFixed)
      random_effects = as.data.frame(fit$omega)
      objDf = as.data.frame(fit$objDf)
      diag_data = as.data.frame(fit)

      #create complete result
      complete_results <- list(
        nlmixr_fit = fit,
        original_data = values$data,
        model_code = model_code_text
      )

      #store all results
      values$fit_result <- list(
        converged = TRUE,
        objective = objDf,
        parameters = param_estimates,
        random_effects = random_effects,
        predictions = diag_data,
        model_code = model_code_text,
        complete_results = complete_results,
        nlmixr_fit = fit  # Store the fit object for diagnostic plots
      )

      showNotification("nlmixr2 model fitting completed successfully!",
                       type = "message", duration = 5)

    }, error = function(e) {
      showNotification(paste("fit fail:", e$message), 
                       type = "error", 
                       duration = 15)

      values$fit_result <- list(
        converged = FALSE,
        error_message = e$message,
        model_code = if(exists("model_code_text")) model_code_text else 'can not generate model code'
      )
      
    }, finally = {
      removeNotification(fitting_notif)
    })
    
  }, ignoreInit = TRUE)

  # Model summary
  output$model_summary <- renderText({
    
    req(values$fit_result)
    
    if(values$fit_result$converged) {
      return(paste("Model fitting completed successfully!",
                   
                   "\nObjective function value:", round(values$fit_result$objective$OBJF[1], 2),
                   
                   "\nNumber of parameters:", nrow(values$fit_result$parameters)))
    } else {
      return(paste("Model fitting failed:", values$fit_result$error_message))
    }
  })
  
  # Parameter estimates table
  output$parameter_estimates <- DT::renderDataTable({
    
    req(values$fit_result)
    
    DT::datatable(values$fit_result$parameters,
                  options = list(dom = 't', pageLength = 10))
  })

  # Random effects table
  output$random_effects <- DT::renderDataTable({
    
    req(values$fit_result)
    
    DT::datatable(values$fit_result$random_effects,
                  options = list(dom = 't', pageLength = 10)) %>%
      DT::formatRound(columns = colnames(values$fit_result$random_effects), digits = 2)
  })

  # obJDF
  output$obJDF <- DT::renderDataTable({
    
    req(values$fit_result)
    
    DT::datatable(values$fit_result$objective,
                  options = list(dom = 't', pageLength = 10))  %>%
      DT::formatRound(columns = colnames(values$fit_result$objective), digits = 2)
  })

  # Diagnostic Plot 1: Population Prediction vs Observed
  output$Plotpop <- renderPlot({
    
    req(values$fit_result)
    
    req(values$fit_result$converged)
    
    plot_data <- values$fit_result$predictions
    
    # Convert back from log scale for plotting if data was log-transformed
    if(input$log_transform_dv) {
      
      plot_data$DV_plot <- exp(plot_data$DV)
      
      plot_data$PRED_plot <- exp(plot_data$PRED)
      
      axis_label <- "Concentration (µg/L)"
    } else {
      plot_data$DV_plot <- plot_data$DV
      
      plot_data$PRED_plot <- plot_data$PRED
      
      axis_label <- "Concentration (µg/L)"
    }
    
    # Calculate R-squared
    lm_model <- lm(DV_plot ~ PRED_plot, data = plot_data)
    r_squared <- summary(lm_model)$r.squared
    
    # Dynamic axis settings
    x_min <- min(plot_data$PRED_plot, na.rm = TRUE)
    
    x_max <- max(plot_data$PRED_plot, na.rm = TRUE)
    
    y_min <- min(plot_data$DV_plot, na.rm = TRUE)
    
    y_max <- max(plot_data$DV_plot, na.rm = TRUE)
    
    
    # Use the same dynamic scale logic as original PK profile
    xy_min <- min(c(x_min, y_min), na.rm = TRUE)
    
    xy_max <- max(c(x_max, y_max), na.rm = TRUE)
    
    y_snap <- c(1, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 200, 500, 1000)
    
    y_upper <- y_snap[which(y_snap >= xy_max)[1]]
    
    if(is.na(y_upper)) y_upper <- ceiling(xy_max)
    
    dynamic_breaks <- y_snap[y_snap <= y_upper & y_snap >= 0.1]
    
    dynamic_breaks <- unique(c(0.1, dynamic_breaks))
    
    # Filter breaks to reasonable range
    plot_min <- max(0.1, xy_min * 0.8)
    
    plot_max <- min(y_upper, xy_max * 1.2)
    
    final_breaks <- dynamic_breaks[dynamic_breaks >= plot_min & dynamic_breaks <= plot_max]
    
    if(length(final_breaks) == 0) {
      final_breaks <- c(round(plot_min, 2), round(plot_max, 2))
    }
    
    ggplot(plot_data, aes(x = PRED_plot, y = DV_plot)) +
      geom_point(size = 2.5, shape = 1) +
      geom_smooth(method = "loess", span = 5/3, se = FALSE, color = "red", linewidth = 1) +
      geom_abline(intercept = 0, slope = 1, color = "black") +
      annotate("text", x = plot_max * 0.95, y = plot_min * 1.1, 
               label = paste("R² =", round(r_squared, 4)), 
               hjust = 1, vjust = 0, size = 5, color = "darkblue") +
      scale_x_continuous(limits = c(plot_min, plot_max), 
                         breaks = final_breaks,
                         labels = sprintf("%.2f", final_breaks)) +
      scale_y_continuous(limits = c(plot_min, plot_max), 
                         breaks = final_breaks,
                         labels = sprintf("%.2f", final_breaks)) +
      theme_bw()+
      theme(axis.title.x = element_text(colour = "black",size = 15, face = "bold"))+
      theme(axis.title.y = element_text(colour = "black",size = 15,face = "bold"))+
      theme(axis.text.x = element_text(colour = "black",size = 15,face = "bold"))+
      theme(axis.text.y = element_text(colour = "black",size = 15,face = "bold"))+
      theme(strip.background =element_rect(fill="#CCCCCC"))+
      theme(legend.title = element_text(colour = "black",size=15, face = "bold"))+
      theme(plot.title = element_text(color="black", size=17, face="bold", hjust = 0.5)) +
      theme(aspect.ratio = 1)+
      xlab("Population prediction (µg/L)")+
      ylab("Obseved concentration (µg/L)")
  })
  
  # Diagnostic Plot 2: Individual Prediction vs Observed
  output$Plotin <- renderPlot({
    req(values$fit_result)
    
    req(values$fit_result$converged)
    
    plot_data <- values$fit_result$predictions
    
    # Convert back from log scale for plotting if data was log-transformed
    if(input$log_transform_dv) {
      
      plot_data$DV_plot <- exp(plot_data$DV)
      
      plot_data$IPRED_plot <- exp(plot_data$IPRED)
      
      axis_label <- "Concentration (µg/L)"
    } else {
      
      plot_data$DV_plot <- plot_data$DV
      
      plot_data$IPRED_plot <- plot_data$IPRED
      
      axis_label <- "Concentration (µg/L)"
    }
    
    # Calculate R-squared
    lm_model <- lm(DV_plot ~ IPRED_plot, data = plot_data)
    
    r_squared <- summary(lm_model)$r.squared
    
    # Dynamic axis settings
    x_min <- min(plot_data$IPRED_plot, na.rm = TRUE)
    
    x_max <- max(plot_data$IPRED_plot, na.rm = TRUE)
    
    y_min <- min(plot_data$DV_plot, na.rm = TRUE)
    
    y_max <- max(plot_data$DV_plot, na.rm = TRUE)
    
    # Use the same dynamic scale logic as original PK profile
    xy_min <- min(c(x_min, y_min), na.rm = TRUE)
    
    xy_max <- max(c(x_max, y_max), na.rm = TRUE)
    
    y_snap <- c(1, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 200, 500, 1000)
    
    y_upper <- y_snap[which(y_snap >= xy_max)[1]]
    
    if(is.na(y_upper)) y_upper <- ceiling(xy_max)
    
    dynamic_breaks <- y_snap[y_snap <= y_upper & y_snap >= 0.1]
    
    dynamic_breaks <- unique(c(0.1, dynamic_breaks))
    
    # Filter breaks to reasonable range
    plot_min <- max(0.1, xy_min * 0.8)
    
    plot_max <- min(y_upper, xy_max * 1.2)
    
    final_breaks <- dynamic_breaks[dynamic_breaks >= plot_min & dynamic_breaks <= plot_max]
    
    if(length(final_breaks) == 0) {
      
      final_breaks <- c(round(plot_min, 2), round(plot_max, 2))
    }
    
    ggplot(plot_data, aes(x = IPRED_plot, y = DV_plot)) +
      geom_point(size = 2.5, shape = 1) +
      geom_smooth(method = "loess", span = 5/3, se = FALSE, color = "red", linewidth = 1) +
      geom_abline(intercept = 0, slope = 1, color = "black") +
      annotate("text", x = plot_max * 0.95, y = plot_min * 1.1, 
               label = paste("R² =", round(r_squared, 4)), 
               hjust = 1, vjust = 0, size = 5, color = "darkblue") +
      scale_x_continuous(limits = c(plot_min, plot_max), 
                         breaks = final_breaks,
                         labels = sprintf("%.2f", final_breaks)) +
      scale_y_continuous(limits = c(plot_min, plot_max), 
                         breaks = final_breaks,
                         labels = sprintf("%.2f", final_breaks)) +
      theme_bw()+
      theme(axis.title.x = element_text(colour = "black",size = 15, face = "bold"))+
      theme(axis.title.y = element_text(colour = "black",size = 15,face = "bold"))+
      theme(axis.text.x = element_text(colour = "black",size = 15,face = "bold"))+
      theme(axis.text.y = element_text(colour = "black",size = 15,face = "bold"))+
      theme(strip.background =element_rect(fill="#CCCCCC"))+
      theme(legend.title = element_text(colour = "black",size=15, face = "bold"))+
      theme(plot.title = element_text(color="black", size=17, face="bold", hjust = 0.5)) +
      theme(aspect.ratio = 1)+
      xlab("Individual predicted (µg/L)")+
      ylab("Obseved concentration (µg/L)")
  })
  
  # Diagnostic Plot 3: CWRES vs PRED
  output$PlotPRCwres <- renderPlot({
    req(values$fit_result)
    
    req(values$fit_result$converged)
    
    plot_data <- values$fit_result$predictions
    
    # Dynamic axis settings for x-axis (PRED)
    x_min <- min(plot_data$PRED, na.rm = TRUE)
    x_max <- max(plot_data$PRED, na.rm = TRUE)
    x_range <- x_max - x_min
    x_breaks <- pretty(c(x_min - x_range*0.1, x_max + x_range*0.1), n = 6)
    
    # Dynamic axis settings for y-axis (CWRES)
    y_min <- min(plot_data$CWRES, na.rm = TRUE)
    
    y_max <- max(plot_data$CWRES, na.rm = TRUE)
    
    y_range <- y_max - y_min
    
    y_breaks <- pretty(c(y_min - y_range*0.1, y_max + y_range*0.1), n = 6)
    
    # Set limits with some padding
    x_limits <- c(min(x_breaks), max(x_breaks))
    
    y_limits <- c(min(y_breaks), max(y_breaks))
    
    ggplot(plot_data, aes(x = PRED, y = CWRES)) +
      geom_point(size = 2.5, shape = 1) +
      geom_abline(intercept = 0, slope = 0, linetype = "dashed", color = "red") +
      geom_smooth(method = "loess", se = FALSE, color = "blue") +
      scale_x_continuous(limits = x_limits, 
                         breaks = x_breaks,
                         labels = sprintf("%.2f", x_breaks)) +
      scale_y_continuous(limits = y_limits, 
                         breaks = y_breaks,
                         labels = sprintf("%.2f", y_breaks)) +
      theme_bw() +
      theme(
        legend.position = c(0.8, 0.87),
        legend.background = element_blank(),
        axis.title = element_text(size = 14),
        plot.title = element_text(size = 14, hjust = 0.5),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12),
        axis.text.x=element_text(size=14),
        axis.text.y=element_text(size=14),
        aspect.ratio = 1
      ) +
      labs(title = "CWRES vs PRED",
           x = "PRED",
           y = "CWRES")
  })
  
  # Diagnostic Plot 4: CWRES vs Time
  output$PlotTCWRES <- renderPlot({
    req(values$fit_result)
    
    req(values$fit_result$converged)
    
    plot_data <- values$fit_result$predictions
    
    # Dynamic axis settings for x-axis (TIME) - similar to original PK profile
    time_min <- min(plot_data$TIME, na.rm = TRUE)
    
    time_max <- max(plot_data$TIME, na.rm = TRUE)
    
    x_breaks <- seq(
      from = floor(time_min / 12) * 12,
      to = ceiling(time_max / 12) * 12,
      by = 12
    )
    
    # If the range is too small for 12-hour intervals, use smaller intervals
    if(length(x_breaks) <= 2) {
      x_breaks <- seq(
        from = floor(time_min / 6) * 6,
        to = ceiling(time_max / 6) * 6,
        by = 6
      )
    }
    
    # Dynamic axis settings for y-axis (CWRES)
    y_min <- min(plot_data$CWRES, na.rm = TRUE)
    
    y_max <- max(plot_data$CWRES, na.rm = TRUE)
    
    y_range <- y_max - y_min
    
    y_breaks <- pretty(c(y_min - y_range*0.1, y_max + y_range*0.1), n = 6)
    
    # Set limits
    x_limits <- c(min(x_breaks), max(x_breaks))
    
    y_limits <- c(min(y_breaks), max(y_breaks))
    
    ggplot(plot_data, aes(x = TIME, y = CWRES)) +
      geom_point(size = 2.5, shape = 1) +
      geom_abline(intercept = 0, slope = 0, linetype = "dashed", color = "red") +
      geom_smooth(method = "loess", se = FALSE, color = "blue") +
      scale_x_continuous(limits = x_limits, 
                         breaks = x_breaks,
                         labels = paste0(x_breaks, "h")) +
      scale_y_continuous(limits = y_limits, 
                         breaks = y_breaks,
                         labels = sprintf("%.2f", y_breaks)) +
      theme_bw() +
      theme(
        legend.position = c(0.8, 0.87),
        legend.background = element_blank(),
        axis.title = element_text(size = 14),
        plot.title = element_text(size = 14, hjust = 0.5),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12),
        axis.text.x=element_text(size=10),
        axis.text.y=element_text(size=12),
        aspect.ratio = 1
      ) +
      labs(title = "CWRES vs time",
           x = "time",
           y = "CWRES")
      
  })
  
  # R-squared summary
  output$r_squared_summary <- renderText({
    req(values$fit_result)
    req(values$fit_result$converged)
    
    plot_data <- values$fit_result$predictions
    
    if(input$log_transform_dv) {
      plot_data$DV_plot <- exp(plot_data$DV)
      plot_data$PRED_plot <- exp(plot_data$PRED)
      plot_data$IPRED_plot <- exp(plot_data$IPRED)
    } else {
      plot_data$DV_plot <- plot_data$DV
      plot_data$PRED_plot <- plot_data$PRED
      plot_data$IPRED_plot <- plot_data$IPRED
    }
    
    # Calculate R-squared values
    lm_pred <- lm(DV_plot ~ PRED_plot, data = plot_data)
    lm_ipred <- lm(DV_plot ~ IPRED_plot, data = plot_data)
    
    r_squared_pred <- summary(lm_pred)$r.squared
    r_squared_ipred <- summary(lm_ipred)$r.squared
    
    paste("Model Performance Summary:",
          "\nPopulation Prediction vs Observed R² =", round(r_squared_pred, 4),
          "\nIndividual Prediction vs Observed R² =", round(r_squared_ipred, 4))
  })
  
  
  #Trace plot
  output$Trace <- renderPlot({
    req(values$fit_result$nlmixr_fit)
    
    xpdb <- xpose_data_nlmixr2(values$fit_result$nlmixr_fit,
                               xp_theme = theme_xp_nlmixr2())
    
    prm_vs_iteration(xpdb)
  })
  

  # Individual plots
  output$individual_plots <- renderPlot({
    req(values$fit_result)
    
    req(values$fit_result$converged)
    
    # Get the nlmixr fit object
    fit <- values$fit_result$nlmixr_fit
    
    # Create individual plots data
    ind_data <- as.data.frame(fit)
    
    if(input$log_transform_dv) {
      
      ind_data$DV_plot <- exp(ind_data$DV)
      
      ind_data$IPRED_plot <- exp(ind_data$IPRED)
      
      ind_data$PRED_plot <- exp(ind_data$PRED)
      
      y_label <- "Concentration (µg/L)"
    } else {
      ind_data$DV_plot <- ind_data$DV
      
      ind_data$IPRED_plot <- ind_data$IPRED
      
      ind_data$PRED_plot <- ind_data$PRED
      
      y_label <- "Concentration (µg/L)"
    }
    
    # Dynamic axis settings for time (x-axis) - similar to original PK profile
    time_min <- min(ind_data$TIME, na.rm = TRUE)
    
    time_max <- max(ind_data$TIME, na.rm = TRUE)
    
    x_breaks <- seq(
      from = floor(time_min / 12) * 12,
      to = ceiling(time_max / 12) * 12,
      by = 12
    )
    
    x_minor_breaks <- seq(
      from = floor(time_min / 6) * 6,
      to = ceiling(time_max / 6) * 6,
      by = 6
    )
    
    # Dynamic axis settings for concentration (y-axis)
    y_snap <- c(0.01, 0.1, 1, 10, 20, 30, 40, 50, 100, 200, 500, 1000)
    
    max_y <- max(c(ind_data$DV_plot, ind_data$IPRED_plot, ind_data$CPRED_plot), na.rm = TRUE)
    
    min_y <- min(c(ind_data$DV_plot, ind_data$IPRED_plot, ind_data$CPRED_plot), na.rm = TRUE)
    
    y_upper <- y_snap[which(y_snap >= max_y)[1]]
    
    dynamic_y_breaks <- y_snap[y_snap <= y_upper]
    
    dynamic_y_breaks <- unique(dynamic_y_breaks)
    
    y_min <- min(dynamic_y_breaks)
    
    y_max <- max(dynamic_y_breaks)
    
    minor_breaks_list <- c()

    if(y_min <= 0.01 && y_max >= 0.01) {
      minor_breaks_list <- c(minor_breaks_list, 0.01 * seq(1, 9, 1))
    }
    
    if(y_min <= 0.1 && y_max >= 0.1) {
      minor_breaks_list <- c(minor_breaks_list, 0.1 * seq(1, 9, 1))
    }
    
    if(y_min <= 1 && y_max >= 1) {
      minor_breaks_list <- c(minor_breaks_list, seq(1, 9, 1))
    }
    
    if(y_min <= 10 && y_max >= 100) {
      minor_breaks_list <- c(minor_breaks_list, 10*seq(1, 9, 1))
    }
    
    minor_y_breaks <- minor_breaks_list[minor_breaks_list >= y_min & minor_breaks_list <= y_max]

    minor_y_breaks <- minor_y_breaks[!minor_y_breaks %in% dynamic_y_breaks]
    
    # Create individual plots similar to xpose ind_plots
    ggplot(ind_data, aes(x = TIME)) +
      geom_line(aes(y = IPRED_plot), color = "#ffbb6f", linewidth = 1) +
      geom_line(aes(y = PRED_plot), color = "#5e4c5f", linewidth = 1) +
      geom_point(aes(y = DV_plot), color = "#999999", size = 2, shape = 1) +
      facet_wrap(~ ID, scales = "free", labeller = label_both) +
      scale_x_continuous(limits = c(time_min, time_max),
                         breaks = x_breaks,
                         minor_breaks = x_minor_breaks) +
      scale_y_log10(limits = c(y_min, y_max),
                    breaks = dynamic_y_breaks,
                    minor_breaks = minor_y_breaks,
                    label = dynamic_y_breaks) +
      theme_bw() +
      theme(
        strip.text = element_text(size = 10),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        aspect.ratio = 1
      ) +
      labs(
        x = "Time (h)",
        y = y_label,
        title = "Individual PK Profiles (golden line: Individual Prediction; purple line: Population Prediction, grey points: Observations)"
      )
    
  })
  

  # Download handler for all results
  output$download_all_results_zip <- downloadHandler(
    filename = function() {
      paste0("nlmixr2_results_", Sys.Date(), ".zip")
    },
    content = function(file) {
      # Create temporary directory
      temp_dir <- tempdir()
      results_dir <- file.path(temp_dir, "nlmixr2_results")
      dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
      
      # Create subdirectories
      plots_dir <- file.path(results_dir, "plots")
      data_dir <- file.path(results_dir, "data")
      model_dir <- file.path(results_dir, "model")
      dir.create(plots_dir, showWarnings = FALSE)
      dir.create(data_dir, showWarnings = FALSE)
      dir.create(model_dir, showWarnings = FALSE)
      
      tryCatch({
        # Save model results if available
        if(!is.null(values$fit_result) && values$fit_result$converged) {
          
          # 1. Save parameter estimates
          write.csv(values$fit_result$parameters, 
                    file.path(data_dir, "parameter_estimates.csv"), 
                    row.names = TRUE)
          
          # 2. Save random effects
          write.csv(values$fit_result$random_effects, 
                    file.path(data_dir, "random_effects.csv"), 
                    row.names = TRUE)
          
          # 3. Save objective function
          write.csv(values$fit_result$objective, 
                    file.path(data_dir, "objective_function.csv"), 
                    row.names = TRUE)
          
          # 4. Save predictions and diagnostic data
          write.csv(values$fit_result$predictions, 
                    file.path(data_dir, "predictions_diagnostics.csv"), 
                    row.names = FALSE)
          
          # 5. Save model code
          writeLines(values$fit_result$model_code, 
                     file.path(model_dir, "nlmixr2_model_code.R"))
          
          # 6. Save model summary
          capture.output(
            print(values$fit_result$nlmixr_fit),
            file = file.path(model_dir, "model_summary.txt")
          )
          
          # 7. Generate and save diagnostic plots
          plot_data <- values$fit_result$predictions
          
          # Convert data for plotting
          if(input$log_transform_dv) {
            plot_data$DV_plot <- exp(plot_data$DV)
            plot_data$PRED_plot <- exp(plot_data$PRED)
            plot_data$IPRED_plot <- exp(plot_data$IPRED)
            axis_label <- "Concentration (µg/L)"
          } else {
            plot_data$DV_plot <- plot_data$DV
            plot_data$PRED_plot <- plot_data$PRED
            plot_data$IPRED_plot <- plot_data$IPRED
            axis_label <- "Concentration (µg/L)"
          }
          
          # Save Population Prediction vs Observed plot
          xy_min <- min(c(plot_data$PRED_plot, plot_data$DV_plot), na.rm = TRUE)
          xy_max <- max(c(plot_data$PRED_plot, plot_data$DV_plot), na.rm = TRUE)
          y_snap <- c(0.1, 1, 10, 20, 30, 40, 50, 100, 200, 500, 1000)
          y_upper <- y_snap[which(y_snap >= xy_max)[1]]
          if(is.na(y_upper)) y_upper <- ceiling(xy_max)
          dynamic_breaks <- y_snap[y_snap <= y_upper & y_snap >= 0.1]
          dynamic_breaks <- unique(c(0.01, dynamic_breaks))
          plot_min <- max(0.01, xy_min * 0.8)
          plot_max <- min(y_upper, xy_max * 1.2)
          final_breaks <- dynamic_breaks[dynamic_breaks >= plot_min & dynamic_breaks <= plot_max]
          if(length(final_breaks) == 0) {
            final_breaks <- c(round(plot_min, 2), round(plot_max, 2))
          }
          
          lm_pred <- lm(DV_plot ~ PRED_plot, data = plot_data)
          r_squared_pred <- summary(lm_pred)$r.squared
          
          p1 <- ggplot(plot_data, aes(x = PRED_plot, y = DV_plot)) +
            geom_point(size = 2.5, shape = 1) +
            geom_smooth(method = "loess", span = 5/3, se = FALSE, color = "red", linewidth = 1) +
            geom_abline(intercept = 0, slope = 1, color = "black") +
            annotate("text", x = plot_max * 0.95, y = plot_min * 1.1, 
                     label = paste("R² =", round(r_squared_pred, 4)), 
                     hjust = 1, vjust = 0, size = 5, color = "darkblue") +
            scale_x_continuous(limits = c(plot_min, plot_max), 
                               breaks = final_breaks,
                               labels = sprintf("%.2f", final_breaks)) +
            scale_y_continuous(limits = c(plot_min, plot_max), 
                               breaks = final_breaks,
                               labels = sprintf("%.2f", final_breaks)) +
            theme_bw()+
            theme(axis.title.x = element_text(colour = "black",size = 15, face = "bold"))+
            theme(axis.title.y = element_text(colour = "black",size = 15,face = "bold"))+
            theme(axis.text.x = element_text(colour = "black",size = 15,face = "bold"))+
            theme(axis.text.y = element_text(colour = "black",size = 15,face = "bold"))+
            theme(strip.background =element_rect(fill="#CCCCCC"))+
            theme(legend.title = element_text(colour = "black",size=15, face = "bold"))+
            theme(plot.title = element_text(color="black", size=17, face="bold", hjust = 0.5)) +
            theme(aspect.ratio = 1)+
            xlab("Population prediction (µg/L)")+
            ylab("Obseved concentration (µg/L)")
          
          ggsave(file.path(plots_dir, "01_pred_vs_observed.png"), p1, 
                 width = 8, height = 8, dpi = 300)
          
          # Save Individual Prediction vs Observed plot
          lm_ipred <- lm(DV_plot ~ IPRED_plot, data = plot_data)
          r_squared_ipred <- summary(lm_ipred)$r.squared
          
          p2 <- ggplot(plot_data, aes(x = IPRED_plot, y = DV_plot)) +
            geom_point(size = 2.5, shape = 1) +
            geom_smooth(method = "loess", span = 5/3, se = FALSE, color = "red", linewidth = 1) +
            geom_abline(intercept = 0, slope = 1, color = "black") +
            annotate("text", x = plot_max * 0.95, y = plot_min * 1.1, 
                     label = paste("R² =", round(r_squared_ipred, 4)), 
                     hjust = 1, vjust = 0, size = 5, color = "darkblue") +
            scale_x_continuous(limits = c(plot_min, plot_max), 
                               breaks = final_breaks,
                               labels = sprintf("%.2f", final_breaks)) +
            scale_y_continuous(limits = c(plot_min, plot_max), 
                               breaks = final_breaks,
                               labels = sprintf("%.2f", final_breaks)) +
            theme_bw()+
            theme(axis.title.x = element_text(colour = "black",size = 15, face = "bold"))+
            theme(axis.title.y = element_text(colour = "black",size = 15,face = "bold"))+
            theme(axis.text.x = element_text(colour = "black",size = 15,face = "bold"))+
            theme(axis.text.y = element_text(colour = "black",size = 15,face = "bold"))+
            theme(strip.background =element_rect(fill="#CCCCCC"))+
            theme(legend.title = element_text(colour = "black",size=15, face = "bold"))+
            theme(plot.title = element_text(color="black", size=17, face="bold", hjust = 0.5)) +
            theme(aspect.ratio = 1)+
            xlab("Population prediction (µg/L)")+
            ylab("Obseved concentration (µg/L)")
          
          ggsave(file.path(plots_dir, "02_ipred_vs_observed.png"), p2, 
                 width = 8, height = 8, dpi = 300)
          
          # Save CWRES vs PRED plot
          x_min <- min(plot_data$PRED, na.rm = TRUE)
          x_max <- max(plot_data$PRED, na.rm = TRUE)
          x_range <- x_max - x_min
          x_breaks <- pretty(c(x_min - x_range*0.1, x_max + x_range*0.1), n = 6)
          y_min <- min(plot_data$CWRES, na.rm = TRUE)
          y_max <- max(plot_data$CWRES, na.rm = TRUE)
          y_range <- y_max - y_min
          y_breaks <- pretty(c(y_min - y_range*0.1, y_max + y_range*0.1), n = 6)
          
          p3 <- ggplot(plot_data, aes(x = PRED, y = CWRES)) +
            geom_point(size = 2.5, shape = 1) +
            geom_abline(intercept = 0, slope = 0, linetype = "dashed", color = "red") +
            geom_smooth(method = "loess", se = FALSE, color = "blue") +
            scale_x_continuous(limits = c(min(x_breaks), max(x_breaks)), 
                               breaks = x_breaks,
                               labels = sprintf("%.2f", x_breaks)) +
            scale_y_continuous(limits = c(min(y_breaks), max(y_breaks)), 
                               breaks = y_breaks,
                               labels = sprintf("%.2f", y_breaks)) +
            theme_bw() +
            theme(
              legend.position = c(0.8, 0.87),
              legend.background = element_blank(),
              axis.title = element_text(size = 14),
              plot.title = element_text(size = 14, hjust = 0.5),
              legend.title = element_text(size = 12),
              legend.text = element_text(size = 12),
              axis.text.x=element_text(size=10),
              axis.text.y=element_text(size=12),
              aspect.ratio = 1
            ) +
            labs(title = "CWRES vs time",
                 x = "time",
                 y = "CWRES")
          
          ggsave(file.path(plots_dir, "03_cwres_vs_pred.png"), p3, 
                 width = 8, height = 8, dpi = 300)
          
          # Save CWRES vs Time plot
          time_min <- min(plot_data$TIME, na.rm = TRUE)
          time_max <- max(plot_data$TIME, na.rm = TRUE)
          t_breaks <- seq(
            from = floor(time_min / 12) * 12,
            to = ceiling(time_max / 12) * 12,
            by = 12
          )
          if(length(t_breaks) <= 2) {
            t_breaks <- seq(
              from = floor(time_min / 6) * 6,
              to = ceiling(time_max / 6) * 6,
              by = 6
            )
          }
          
          p4 <- ggplot(plot_data, aes(x = TIME, y = CWRES)) +
            geom_point(size = 2.5, shape = 1) +
            geom_abline(intercept = 0, slope = 0, linetype = "dashed", color = "red") +
            geom_smooth(method = "loess", se = FALSE, color = "blue") +
            scale_x_continuous(limits = c(min(t_breaks), max(t_breaks)), 
                               breaks = t_breaks,
                               labels = paste0(t_breaks, "h")) +
            scale_y_continuous(limits = c(min(y_breaks), max(y_breaks)), 
                               breaks = y_breaks,
                               labels = sprintf("%.2f", y_breaks)) +
            theme_bw() +
            theme(
              legend.position = c(0.8, 0.87),
              legend.background = element_blank(),
              axis.title = element_text(size = 14),
              plot.title = element_text(size = 14, hjust = 0.5),
              legend.title = element_text(size = 12),
              legend.text = element_text(size = 12),
              axis.text.x=element_text(size=10),
              axis.text.y=element_text(size=12),
              aspect.ratio = 1
            ) +
            labs(title = "CWRES vs time",
                 x = "time",
                 y = "CWRES")
          
          ggsave(file.path(plots_dir, "04_cwres_vs_time.png"), p4, 
                 width = 8, height = 8, dpi = 300)
          
          # Save Individual plots
          ind_data <- as.data.frame(values$fit_result$nlmixr_fit)
          
          if(input$log_transform_dv) {
            
            ind_data$DV_plot <- exp(ind_data$DV)
            
            ind_data$IPRED_plot <- exp(ind_data$IPRED)
            
            ind_data$PRED_plot <- exp(ind_data$PRED)
            
            y_label <- "Concentration (µg/L)"
          } else {
            ind_data$DV_plot <- ind_data$DV
            
            ind_data$IPRED_plot <- ind_data$IPRED
            
            ind_data$PRED_plot <- ind_data$PRED
            
            y_label <- "Concentration (µg/L)"
          }
          
          # Dynamic axis settings for time (x-axis) - similar to original PK profile
          time_min <- min(ind_data$TIME, na.rm = TRUE)
          
          time_max <- max(ind_data$TIME, na.rm = TRUE)
          
          x_breaks <- seq(
            from = floor(time_min / 12) * 12,
            to = ceiling(time_max / 12) * 12,
            by = 12
          )
          
          x_minor_breaks <- seq(
            from = floor(time_min / 6) * 6,
            to = ceiling(time_max / 6) * 6,
            by = 6
          )
          
          # Dynamic axis settings for concentration (y-axis)
          y_snap <- c(0.01, 0.1, 1, 10, 20, 30, 40, 50, 100, 200, 500, 1000)
          
          max_y <- max(c(ind_data$DV_plot, ind_data$IPRED_plot, ind_data$CPRED_plot), na.rm = TRUE)
          
          min_y <- min(c(ind_data$DV_plot, ind_data$IPRED_plot, ind_data$CPRED_plot), na.rm = TRUE)
          
          y_upper <- y_snap[which(y_snap >= max_y)[1]]
          
          dynamic_y_breaks <- y_snap[y_snap <= y_upper]
          
          dynamic_y_breaks <- unique(dynamic_y_breaks)
          
          y_min <- min(dynamic_y_breaks)
          
          y_max <- max(dynamic_y_breaks)
          
          minor_breaks_list <- c()
          
          if(y_min <= 0.01 && y_max >= 0.01) {
            minor_breaks_list <- c(minor_breaks_list, 0.01 * seq(1, 9, 1))
          }
          
          if(y_min <= 0.1 && y_max >= 0.1) {
            minor_breaks_list <- c(minor_breaks_list, 0.1 * seq(1, 9, 1))
          }
          
          if(y_min <= 1 && y_max >= 1) {
            minor_breaks_list <- c(minor_breaks_list, seq(1, 9, 1))
          }
          
          if(y_min <= 10 && y_max >= 100) {
            minor_breaks_list <- c(minor_breaks_list, 10*seq(1, 9, 1))
          }
          
          minor_y_breaks <- minor_breaks_list[minor_breaks_list >= y_min & minor_breaks_list <= y_max]
          
          minor_y_breaks <- minor_y_breaks[!minor_y_breaks %in% dynamic_y_breaks]
          
          # Create individual plots similar to xpose ind_plots
          p5 = ggplot(ind_data, aes(x = TIME)) +
            geom_line(aes(y = IPRED_plot), color = "#ffbb6f", linewidth = 1) +
            geom_line(aes(y = PRED_plot), color = "#5e4c5f", linewidth = 1) +
            geom_point(aes(y = DV_plot), color = "#999999", size = 2, shape = 1) +
            facet_wrap(~ ID, scales = "free", labeller = label_both) +
            scale_x_continuous(limits = c(time_min, time_max),
                               breaks = x_breaks,
                               minor_breaks = x_minor_breaks) +
            scale_y_log10(limits = c(y_min, y_max),
                          breaks = dynamic_y_breaks,
                          minor_breaks = minor_y_breaks,
                          label = dynamic_y_breaks) +
            theme_bw() +
            theme(
              strip.text = element_text(size = 10),
              axis.title.x = element_text(size = 14),
              axis.title.y = element_text(size = 14),
              axis.text.x = element_text(size = 10),
              axis.text.y = element_text(size = 10),
              aspect.ratio = 1
            ) +
            labs(
              x = "Time (h)",
              y = y_label,
              title = "Individual PK Profiles (golden line: Individual Prediction; purple line: Population Prediction, grey points: Observations)"
            )
          
          ggsave(file.path(plots_dir, "05_individual_profiles.png"), p5, 
                 width = 12, height = 10, dpi = 300)
          
          # Create analysis summary report
          report_content <- paste0(
            "nlmixr2 PK Model Analysis Report\n",
            "================================\n\n",
            "Analysis Date: ", Sys.Date(), "\n\n",
            "Model Configuration:\n",
            "- PK Structure: ", input$pk_model, "\n",
            "- Error Model: ", input$error_model, "\n",
            "- Log Transform DV: ", input$log_transform_dv, "\n",
            "- Selected Covariates: ", ifelse(is.null(input$selected_covariates), "None", paste(input$selected_covariates, collapse = ", ")), "\n\n",
            "Model Performance:\n",
            "- Objective Function: ", round(values$fit_result$objective$OBJF[1], 2), "\n",
            "- Population Prediction R²: ", round(r_squared_pred, 4), "\n",
            "- Individual Prediction R²: ", round(r_squared_ipred, 4), "\n\n",
            "Files Included:\n",
            "- /data/: Parameter estimates, random effects, predictions\n",
            "- /model/: Model code and summary\n",
            "- /plots/: All diagnostic plots (PNG format)\n\n",
            "Note: All plots are saved at 300 DPI for publication quality.\n"
          )
          
          writeLines(report_content, file.path(results_dir, "README.txt"))
        }
        
        # Save original data if available
        if(!is.null(values$data)) {
          write.csv(values$data, 
                    file.path(data_dir, "original_data.csv"), 
                    row.names = FALSE)
        }
        
        # Create ZIP file
        files_to_zip <- list.files(results_dir, recursive = TRUE, full.names = TRUE)
        if(length(files_to_zip) > 0) {
          zip(file, files = files_to_zip, 
              flags = "-r9Xq", 
              extras = paste("-j", results_dir))
        }
        
      }, error = function(e) {
        showNotification(paste("Error creating download file:", e$message), 
                         type = "error", duration = 10)
      })
    },
    contentType = "application/zip"
  )
}

# Run the application 
shinyApp(ui = ui, server = server)