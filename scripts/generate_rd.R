# Generates R CMD check-compliant man/*.Rd files by pairing roxygen2 comments
# with live function formals() introspection (zero signature drift!).

r_files <- sort(list.files("R", pattern = "\\.R$", full.names = TRUE))
env <- new.env(parent = globalenv())
for (f in r_files) {
  if (!grepl("data\\.R$", f)) source(f, local = env, encoding = "UTF-8")
}

dir.create("man", showWarnings = FALSE, recursive = TRUE)

format_default <- function(val) {
  if (missing(val)) return(NULL)
  if (is.symbol(val) && !nzchar(as.character(val))) return(NULL)
  one_line <- paste(deparse(val, width.cutoff = 500L), collapse = " ")
  if (nchar(one_line) <= 65L) return(one_line)
  deparse(val, width.cutoff = 50L)
}

format_usage_fn <- function(fn_name, fn_obj, is_s3_print = FALSE) {
  args <- formals(fn_obj)
  parts <- character(length(args))
  nms <- names(args)
  for (i in seq_along(args)) {
    def <- format_default(args[[i]])
    if (is.null(def)) {
      parts[i] <- nms[i]
    } else if (length(def) == 1L) {
      parts[i] <- paste0(nms[i], " = ", def)
    } else {
      parts[i] <- paste(
        c(paste0(nms[i], " = ", def[1L]), paste0("  ", trimws(def[-1L]))),
        collapse = "\n"
      )
    }
  }
  prefix <- if (is_s3_print && grepl("^(plot|print|summary)\\.", fn_name)) {
    meth <- sub("\\..*$", "", fn_name)
    cls <- sub("^[^.]+\\.", "", fn_name)
    sprintf("\\method{%s}{%s}(", meth, cls)
  } else {
    sprintf("%s(", fn_name)
  }
  indent_str <- strrep(" ", min(nchar(prefix), 8L))
  max_w <- 85L
  if (length(parts) == 0L) return(paste0(prefix, ")"))

  lines <- character(0L)
  cur <- prefix
  for (i in seq_along(parts)) {
    sep <- if (i < length(parts)) ", " else ")"
    tok <- paste0(parts[i], sep)
    has_nl <- grepl("\n", tok, fixed = TRUE)
    cand <- paste0(cur, tok)
    if (!has_nl && nchar(cand) <= max_w) {
      cur <- cand
    } else {
      if (nzchar(trimws(cur)) && cur != prefix) {
        lines <- c(lines, sub(", $", ",", cur))
        cur <- paste0(indent_str, tok)
      } else {
        cur <- cand
      }
      if (grepl("\n", cur, fixed = TRUE)) {
        split_tok <- strsplit(cur, "\n", fixed = TRUE)[[1L]]
        lines <- c(lines, split_tok[-length(split_tok)])
        cur <- paste0(indent_str, trimws(split_tok[length(split_tok)]))
      }
    }
  }
  lines <- c(lines, cur)
  paste(lines, collapse = "\n")
}

parse_roxy_blocks <- function(filepath) {
  lines <- readLines(filepath, encoding = "UTF-8")
  blocks <- list()
  i <- 1L
  n <- length(lines)
  while (i <= n) {
    if (grepl("^#'", lines[i])) {
      roxy <- character(0L)
      while (i <= n && grepl("^#'", lines[i])) {
        roxy <- c(roxy, sub("^#'\\s?", "", lines[i]))
        i <- i + 1L
      }
      # Find object name on next non-empty line
      while (i <= n && !nzchar(trimws(lines[i]))) i <- i + 1L
      if (i <= n) {
        obj_line <- trimws(lines[i])
        obj_name <- if (grepl("<-", obj_line)) {
          trimws(sub("<-.*$", "", obj_line))
        } else if (grepl("^\"[A-Za-z0-9_]+\"$", obj_line)) {
          gsub("\"", "", obj_line)
        } else {
          NA_character_
        }
        blocks[[length(blocks) + 1L]] <- list(name = obj_name, roxy = roxy, file = filepath)
      }
    }
    i <- i + 1L
  }
  blocks
}

all_blocks <- unlist(lapply(r_files, parse_roxy_blocks), recursive = FALSE)

# Group by @rdname or primary object name (only exported objects + datasets)
ns_lines <- readLines("NAMESPACE", encoding = "UTF-8")
exports <- sub("^export\\(([^)]+)\\)$", "\\1", grep("^export\\(", ns_lines, value = TRUE))
s3_meths <- grep("^S3method\\(", ns_lines, value = TRUE)
s3_names <- vapply(s3_meths, function(s) {
  inner <- sub("^S3method\\(([^)]+)\\)$", "\\1", s)
  pts <- trimws(strsplit(inner, ",")[[1L]])
  paste0(pts[1L], ".", pts[2L])
}, character(1L))
datasets <- c("wheat_rowcol_trial", "maize_alpha_trial", "sorghum_missing_trial")

parse_tags <- function(roxy_lines) {
  # First paragraph before @tag is title (+ optional description if no @description)
  tags <- list(title = "", description = character(), details = character(),
               params = list(), return = character(), references = character(),
               examples = character(), format = character(), source = character(),
               rdname = NULL, export = FALSE)
  cur_tag <- "title"
  cur_param <- NULL
  for (ln in roxy_lines) {
    if (grepl("^@([A-Za-z]+)", ln)) {
      m <- regexpr("^@([A-Za-z]+)", ln)
      tag <- substring(ln, 2L, attr(m, "match.length"))
      rest <- trimws(substring(ln, attr(m, "match.length") + 1L))
      if (tag == "export") {
        tags$export <- TRUE
        cur_tag <- "none"
      } else if (tag == "rdname") {
        tags$rdname <- rest
        cur_tag <- "none"
      } else if (tag == "param") {
        sp <- regexpr("\\s+", rest)
        if (sp > 0L) {
          p_nm <- substring(rest, 1L, sp - 1L)
          p_desc <- trimws(substring(rest, sp + 1L))
        } else {
          p_nm <- rest; p_desc <- ""
        }
        cur_param <- p_nm
        tags$params[[p_nm]] <- p_desc
        cur_tag <- "param"
      } else if (tag %in% c("description", "details", "return", "references",
                            "examples", "format", "source", "title")) {
        cur_tag <- tag
        if (nzchar(rest)) tags[[tag]] <- c(tags[[tag]], rest)
      } else {
        cur_tag <- "none"
      }
    } else {
      if (cur_tag == "title") {
        if (!nzchar(trimws(ln)) && nzchar(tags$title)) {
          cur_tag <- "description"
        } else if (nzchar(trimws(ln))) {
          tags$title <- if (nzchar(tags$title)) paste(tags$title, trimws(ln)) else trimws(ln)
        }
      } else if (cur_tag == "param" && !is.null(cur_param)) {
        if (nzchar(trimws(ln))) {
          tags$params[[cur_param]] <- paste(tags$params[[cur_param]], trimws(ln))
        }
      } else if (cur_tag %in% c("description", "details", "return", "references",
                                "examples", "format", "source")) {
        tags[[cur_tag]] <- c(tags[[cur_tag]], ln)
      }
    }
  }
  tags
}

# Build Rd grouped by target topic
topics <- list()
for (blk in all_blocks) {
  nm <- blk$name
  if (is.na(nm)) next
  is_doc_target <- (nm %in% exports) || (nm %in% s3_names) || (nm %in% datasets)
  if (!is_doc_target) next
  tg <- parse_tags(blk$roxy)
  topic <- if (!is.null(tg$rdname)) tg$rdname else nm
  if (is.null(topics[[topic]])) {
    topics[[topic]] <- list(name = topic, aliases = character(), usages = character(),
                            tags = tg, is_dataset = (nm %in% datasets),
                            all_params = tg$params, fn_names = character())
  }
  tp <- topics[[topic]]
  tp$aliases <- unique(c(tp$aliases, nm))
  if (!(nm %in% datasets) && exists(nm, envir = env, inherits = FALSE)) {
    fn_obj <- get(nm, envir = env)
    if (is.function(fn_obj)) {
      tp$usages <- c(tp$usages, format_usage_fn(nm, fn_obj, is_s3_print = (nm %in% s3_names)))
      tp$fn_names <- c(tp$fn_names, nm)
    }
  }
  for (p_nm in names(tg$params)) {
    if (is.null(tp$all_params[[p_nm]])) tp$all_params[[p_nm]] <- tg$params[[p_nm]]
  }
  topics[[topic]] <- tp
}

clean_rd_text <- function(vec) {
  txt <- paste(vec, collapse = "\n")
  txt <- trimws(txt)
  # Escape bare % outside comments/Rd macros if needed
  gsub("([^\\\\])%", "\\1\\\\%", txt)
}

for (topic_nm in names(topics)) {
  tp <- topics[[topic_nm]]
  tg <- tp$tags
  lines_out <- c(
    "% Generated cleanly by scripts/generate_rd.R",
    sprintf("\\name{%s}", topic_nm)
  )
  for (al in tp$aliases) lines_out <- c(lines_out, sprintf("\\alias{%s}", al))
  if (tp$is_dataset) lines_out <- c(lines_out, "\\docType{data}")
  lines_out <- c(lines_out, sprintf("\\title{%s}", clean_rd_text(tg$title)))

  if (length(tp$usages) > 0L) {
    lines_out <- c(lines_out, "\\usage{", paste(tp$usages, collapse = "\n\n"), "}")
  } else if (tp$is_dataset) {
    lines_out <- c(lines_out, sprintf("\\usage{data(%s)}", topic_nm))
  }

  # Match formal argument order cleanly for R CMD check codoc
  if (length(tp$fn_names) > 0L) {
    ordered_args <- unique(unlist(lapply(tp$fn_names, function(fn_n) names(formals(get(fn_n, envir = env))))))
    arg_lines <- character(0L)
    for (an in ordered_args) {
      desc <- tp$all_params[[an]]
      if (is.null(desc) || !nzchar(desc)) desc <- "Optional parameter."
      an_esc <- if (an == "...") "\\dots" else an
      arg_lines <- c(arg_lines, sprintf("\\item{%s}{%s}", an_esc, clean_rd_text(desc)))
    }
    if (length(arg_lines) > 0L) {
      lines_out <- c(lines_out, "\\arguments{", arg_lines, "}")
    }
  }

  desc_txt <- clean_rd_text(tg$description)
  if (!nzchar(desc_txt)) desc_txt <- clean_rd_text(tg$title)
  lines_out <- c(lines_out, "\\description{", desc_txt, "}")

  if (length(tg$details) > 0L && nzchar(clean_rd_text(tg$details))) {
    lines_out <- c(lines_out, "\\details{", clean_rd_text(tg$details), "}")
  }
  if (length(tg$format) > 0L && nzchar(clean_rd_text(tg$format))) {
    lines_out <- c(lines_out, "\\format{", clean_rd_text(tg$format), "}")
  }
  if (length(tg$return) > 0L && nzchar(clean_rd_text(tg$return))) {
    lines_out <- c(lines_out, "\\value{", clean_rd_text(tg$return), "}")
  }
  if (length(tg$source) > 0L && nzchar(clean_rd_text(tg$source))) {
    lines_out <- c(lines_out, "\\source{", clean_rd_text(tg$source), "}")
  }
  if (length(tg$references) > 0L && nzchar(clean_rd_text(tg$references))) {
    lines_out <- c(lines_out, "\\references{", clean_rd_text(tg$references), "}")
  }
  if (length(tg$examples) > 0L && nzchar(clean_rd_text(tg$examples))) {
    # Do not escape % inside R examples? Actually in Rd \examples{}, % IS a comment unless escaped!
    ex_txt <- paste(tg$examples, collapse = "\n")
    ex_txt <- gsub("([^\\\\])%", "\\1\\\\%", ex_txt)
    lines_out <- c(lines_out, "\\examples{", ex_txt, "}")
  }
  if (tp$is_dataset) lines_out <- c(lines_out, "\\keyword{datasets}")

  writeLines(lines_out, file.path("man", paste0(topic_nm, ".Rd")), useBytes = TRUE)
}

cat(sprintf("Generated %d .Rd documentation files in man/.\n", length(topics)))
