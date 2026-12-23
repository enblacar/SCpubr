\donttest{
  # Check Suggests.
  value <- SCpubr:::check_suggests(function_name = "do_ActivityHeatmap", passive = TRUE)
  
  if (isTRUE(value)){
    # Consult the full documentation in https://enblacar.github.io/SCpubr-book/
    
    # Define your Seurat object.
    seurat_obj <- readRDS(system.file("extdata/seurat_dataset_example.rds", package = "SCpubr"))
    
    # Genes have to be unique.
    genes <- list("A" = rownames(seurat_obj)[1:5],
                  "B" = rownames(seurat_obj)[6:10],
                  "C" = rownames(seurat_obj)[11:15])
    
    # Default parameters.
    p <- SCpubr::do_ActivityHeatmap(sample = seurat_obj,
                                    input_gene_list = genes,
                                    nbin = 1,
                                    ctrl = 5,
                                    flavor = "Seurat",
                                    subsample = NA,
                                    verbose = FALSE)
    p
    
  } else if (base::isFALSE(value)){
    message("This function can not be used without its suggested packages.")
    message("Check out which ones are needed using `SCpubr::state_dependencies()`.")
  }
}
