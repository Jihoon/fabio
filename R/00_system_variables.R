# define system variables ----------------------------------------------------------------

# # Determine the output directory based on the branch
# branch_name <- system("git symbolic-ref --short HEAD", intern = TRUE)
# if (branch_name == "data-1986-2013") {
#   output_dir <- "/mnt/nfs_fineprint/tmp/fabio/v1.2/8613"
# } else if (branch_name == "data-2010-current") {
#   output_dir <- "/mnt/nfs_fineprint/tmp/fabio/v1.2/current"
# } else {
#   stop("Unknown branch!")
# }

output_dir <- "H:/MyDocuments/Data/FABIO/output"
# Inputs should be the version with internalized losses.
input_dir_loss <- "H:/MyDocuments/Data/FABIO/input_losses" # With loss columns 
input_dir <- "H:/MyDocuments/Data/FABIO/input"  # Without loss columns

# Ensure the directory exists
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# # Use the output_dir in your code
# write.csv(data, file.path(output_dir, "output.csv"))


# Determine years
years <- 2010:2022