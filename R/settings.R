library(ggplot2)
library(svglite)

#Significance colors
upregulated_color = "#a51e22"
downregulated_color = "#1e5886"

#Group colors
ins_color = "#003f5c"
ex_color = "#ffa600"

#Treatment colors
ins_pre_color = "#003f5c"
ins_post_color = "#7a5195"
ex_pre_color = "#ffa600"
ex_post_color = "#ef5675"

#GO term colors
go_bp_color = "#09283C"
go_cc_color = "#DE8787"
go_mf_color = "#F2EBBB"

#Treatment color call for ggplot
color_manual_treatment <- scale_color_manual(
        values = c(
            "insulin" = ins_color,
            "exercise" = ex_color),
        labels = c(
            "insulin" = "Insulin",
            "exercise" = "Exercise")
        )

#Condition color call for ggplot
color_manual_condition <- scale_color_manual(
        values = c(
            "insulin_pre" = ins_pre_color,
            "insulin_post" = ins_post_color,
            "exercise_pre" = ex_pre_color,
            "exercise_post" = ex_post_color),
        labels = c(
            "insulin_pre" = "Ins. Pre",
            "insulin_post" = "Ins. Post",
            "exercise_pre" = "Ex. Pre",
            "exercise_post" = "Ex. Post")
        )

#Treatment fill call for ggplot
fill_manual_treatment <- scale_fill_manual(
        values = c(
            "insulin" = ins_color,
            "exercise" = ex_color),
        labels = c(
            "insulin" = "Insulin",
            "exercise" = "Exercise")
        )

#Condition fill call for ggplot
fill_manual_condition <- scale_fill_manual(
        values = c(
            "insulin_pre" = ins_pre_color,
            "insulin_post" = ins_post_color,
            "exercise_pre" = ex_pre_color,
            "exercise_post" = ex_post_color),
        labels = c(
            "insulin_pre" = "Ins. Pre",
            "insulin_post" = "Ins. Post",
            "exercise_pre" = "Ex. Pre",
            "exercise_post" = "Ex. Post")
        )

#Group x-axis call for ggplot
scale_discrete_group <- scale_x_discrete(labels = c(
        "con" = "CON",
        "dcon" = "DCON",
        "hed" = "HED",
        "med" = "MED"))

#Set ggplot theme
theme_set(
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",
                                fill=NA,
                                linewidth = 0.25),
    panel.grid.minor=element_blank(),
    panel.grid.major = element_blank(),
    plot.background = element_rect(fill = "white", linewidth = 0),
    plot.title = element_text(size = 8,
                              margin = margin(0, 0, 0, 0),
                              hjust = 0),
    axis.line = element_blank(),
    axis.text = element_text(color = "black", family = "sans"),
    axis.title = element_text(size = 8, family = "sans"),
    text = element_text(size = 8,
                        color = "black",
                        family = "sans"),
    legend.title = element_blank(),
    legend.key = element_blank(),
    legend.key.size = (unit(3, "mm")),
    legend.position = "right",
    legend.justification = c(0, 1),
    legend.box.just = "left",
    legend.margin = margin(0, 0, -5, 0),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    title = element_text(size = 6, family = "sans"),
    strip.background = element_blank()
  )
)
