include(joinpath(@__DIR__, "..", "src", "includes.jl"))

const PARAMETER_TABLE_DIR = joinpath(REPO_ROOT, "results", "tables")

function parameters_table_main()
    mkpath(PARAMETER_TABLE_DIR)
    path = joinpath(PARAMETER_TABLE_DIR, "algorithm_parameters.tex")
    open(path, "w") do io
        println(io, "\\begin{table}[H]\\centering")
        println(io, "\\caption{Parameter settings used in all numerical experiments.}")
        println(io, "\\label{tab:algorithm_parameters}")
        println(io, "\\begin{tabular}{ll}\\toprule")
        println(io, "Method & Parameter setting \\\\ \\midrule")
        println(io, "AEFBFP & \\(\\mu=0.32\\), \\(\\tau_0=0.05\\), ",
                    "\\(\\xi_k=(k+1)^{-1.11}\\), ",
                    "\\(\\sigma_k=0.024(k+2)^{-0.97}\\) \\\\")
        println(io, "VAFBS & \\(\\delta=0.5\\), \\(\\ell=0.5\\), ",
                    "\\(\\mu=0.5\\), \\(\\gamma=1\\), ",
                    "\\(\\alpha_n=0.01/n\\), \\(f(x)=0.9x\\) \\\\")
        println(io, "MDITSM & \\(\\mu=0.9\\), \\(\\lambda_1=0.1\\), ",
                    "\\(\\alpha_n=1-10^{-n}\\), ",
                    "\\(\\beta_n=0.1-(n+1000)^{-1}\\), ",
                    "\\(\\theta_n=0.45-(n+1000)^{-1}\\), ",
                    "\\(\\mu_n=p_n=n^{-2}\\) \\\\")
        println(io, "RFBSM & \\(\\lambda_0=1\\), \\(\\theta=1\\), \\(\\mu=0.9\\) \\\\")
        println(io, "IRFBSM & \\(\\lambda_0=1\\), \\(\\theta=1\\), ",
                    "\\(\\mu=0.9\\), \\(\\alpha=0.04\\) \\\\")
        println(io, "IFRAB & \\(\\delta_0=0.1\\), \\(\\delta_1=0.3\\), ",
                    "\\(\\bar r=0.3\\), \\(\\bar\\vartheta=0.04\\), ",
                    "\\(\\sigma_n=0.005/(3n+25000)\\), ",
                    "\\(c_n=(n^2+1)^{-1}\\) \\\\")
        println(io, "\\bottomrule\\end{tabular}\\end{table}")
    end
    println(path)
end

if abspath(PROGRAM_FILE) == @__FILE__
    parameters_table_main()
end
