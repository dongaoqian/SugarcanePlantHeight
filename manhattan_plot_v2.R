    #!/usr/bin/env Rscript

    # Usage: Rscript plot_manhattan.R <input_data_file> <output_file_prefix> <p_value_threshold> [kmer2Gene_list_file]
    # Example: Rscript plot_manhattan.R sigkmer.plot.txt sigkmer 1e-7 kmer2Gene.list

    argv <- commandArgs(TRUE)

    # Check number of command line arguments
    if (length(argv) < 3) {
      stop("Usage: Rscript plot_manhattan.R <input_data_file> <output_file_prefix> <p_value_threshold> [kmer2Gene_list_file]", call. = FALSE)
    }

    # Load CMplot package
    library('CMplot')

    # Read main data file
    # Assumes 'a' has format: Col1=SNP/Kmer ID, Col2=Chromosome, Col3=Position, Col4=P-value.
    # CMplot will identify columns by order if no header.
    a <- read.table(argv[1], header = FALSE)

    # Initialize highlight data to NULL
    highlight_snps <- NULL
    highlight_genes <- NULL

    # Check if the fourth argument (file for highlighting) is provided
    if (length(argv) >= 4) {
      highlight_file_path <- argv[4]
      if (file.exists(highlight_file_path)) {
        # Read highlight file
        # Assumes kmer2Gene.list is a two-column file: Col1=SNP/Kmer ID, Col2=Gene Name
        # Assumes no header and tab-separated
        highlight_data <- read.table(highlight_file_path, header = FALSE, sep = "\t")
        
        # Check if file has at least two columns
        if (ncol(highlight_data) >= 2) {
          highlight_snps <- highlight_data$V1 # First column as SNP/Kmer ID
          highlight_genes <- highlight_data$V2 # Second column as gene name
          cat(paste0("Successfully read ", length(highlight_snps), " SNP/Kmer IDs for highlighting from '", highlight_file_path, "'.\n"))
        } else {
          warning(paste0("Warning: Highlight file '", highlight_file_path, "' has insufficient columns (expected at least two: SNP/Kmer ID and gene name). Skipping highlight function.\n"))
        }
      } else {
        warning(paste0("Warning: Highlight file '", highlight_file_path, "' not found. Skipping highlight function.\n"))
      }
    }

    # Plot Manhattan plot
    CMplot(a,
           plot.type = 'm',
           file = 'png',
           file.name = argv[2],
           col = c('#98b8d4', '#e29392'), # Alternating chromosome colors (light blue and light pink)
           threshold = as.numeric(argv[3]), # P-value threshold
           threshold.col = 'red', # Threshold line color
           threshold.lty = 2,     # Threshold line type (dashed)
           threshold.lwd = 1,     # Threshold line width
           amplify = TRUE,        # Amplify significant signal regions
           signal.cex = c(1,1),   # Size of significant signal points
           signal.pch = c(20,20), # Shape of significant signal points (solid circle)
           signal.col = NULL,     # Color of significant signal points (NULL means use threshold.col)
           dpi = 326,             # Output image resolution
           cex = 0.6,             # Overall text and point scaling factor
           conf.int = TRUE,       # Display confidence interval
           conf.int.col = 'grey', # Confidence interval color
           box = FALSE,           # Do not draw plot box
           main = '',             # Main title (empty)
           ylab = expression(-log[10](italic(p))), # Y-axis label
           width = 8,            # Output image width
           height = 4,            # Output image height
           
           # --- Highlight and text annotation parameters ---
           highlight = highlight_snps,      # List of SNP/Kmer IDs to highlight
           highlight.text = highlight_genes, # Text labels for highlighted points
           highlight.col = "blue",          # Color of highlighted points
           highlight.cex = 1.2,             # Size of highlighted points (slightly larger than normal)
           highlight.pch = 19,              # Shape of highlighted points (solid circle)
           highlight.text.cex = 0.6,        # Reduced text size
           highlight.text.col = "darkblue", # Color of highlight text
           highlight.text.font = 2          # Bold font for highlight text (optional)
           # Removed: highlight.text.angle, highlight.text.xadj, highlight.text.yadj
           # --- End Optimization ---
    )

    cat(paste0("Manhattan plot saved to: ", argv[2], ".png\n"))
    
