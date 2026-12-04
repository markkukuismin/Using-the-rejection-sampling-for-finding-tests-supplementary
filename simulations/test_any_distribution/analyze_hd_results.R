
df = read.table("simulations/test_any_distribution/results/mvdemo_hd.txt",
                header = TRUE)

idx = df$method == "method"

df = df[!idx, ]

write.table(df,
            "simulations/test_any_distribution/results/mvdemo_hd_clean.txt",
            row.names = FALSE)
