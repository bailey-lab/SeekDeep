//
// SeekDeep - A library for analyzing amplicon sequence data
// Copyright (C) 2012-2026 Nicholas Hathaway <nicholas.hathaway@umassmed.edu>,
// Jeffrey Bailey <Jeffrey.Bailey@umassmed.edu>
//
// This file is part of SeekDeep.
//
// SeekDeep is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// SeekDeep is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with SeekDeep.  If not, see <http://www.gnu.org/licenses/>.
//
//
//The read_counts_by_stage of the PMO: how many reads were left after each stage of the pipeline, for every library sample, one target or one sample.
//Stage names come from the PMO, so this works for any pipeline. The server sends
//{"stages":[], "extraFields":[], "rows":[{"name", "totalRaw", "targets", "reads":[], "extras":{field:[]}}]} with null for stages without counts.

var rcStageColors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"];

function rcStageColor(pos){
	return rcStageColors[pos % rcStageColors.length];
}

function rcFormatCount(val){
	if(null === val || undefined === val){
		return "NA";
	}
	return Number.isInteger(val) ? d34.format(",")(val) : d34.format(",.2f")(val);
}

function rcFormatFrac(val){
	return null === val || undefined === val || isNaN(val) ? "NA" : d34.format(".1%")(val);
}

//the values of a row for the chosen count, reads or one of the extra fields
function rcRowValues(row, field){
	if("reads" === field){
		return row["reads"];
	}
	return row["extras"][field];
}

//the first stage with a value, what fractions are taken of
function rcFirstValue(values){
	for(var pos = 0; pos < values.length; ++pos){
		if(null !== values[pos] && values[pos] > 0){
			return values[pos];
		}
	}
	return null;
}

function rcLastValue(values){
	for(var pos = values.length - 1; pos >= 0; --pos){
		if(null !== values[pos]){
			return values[pos];
		}
	}
	return null;
}

function rcSaveText(text, fileName){
	var blob = new Blob([text], {type: "text/tab-separated-values"});
	var url = URL.createObjectURL(blob);
	var link = document.createElement("a");
	link.href = url;
	link.download = fileName;
	document.body.appendChild(link);
	link.click();
	document.body.removeChild(link);
	setTimeout(function(){ URL.revokeObjectURL(url); }, 1000);
}

//column names that are safe as DataTables data keys
function rcColName(name){
	return name.replace(/[^A-Za-z0-9_]/g, "_");
}

/**@brief A funnel, a centered bar per stage with its count and the fraction of the first stage
 *
 * @param labels the bar names
 * @param values a count per bar, null for no count
 * @param colors a color per bar
 */
function rcDrawFunnel(selector, title, labels, values, colors, countLabel){
	var div = d34.select(selector);
	div.selectAll("*").remove();
	div.append("h4").text(title);
	var first = rcFirstValue(values);
	var barHeight = 26;
	var gap = 6;
	var labelWidth = 220;
	var barWidth = 420;
	var textWidth = 220;
	var width = labelWidth + barWidth + textWidth;
	var height = labels.length * (barHeight + gap) + 10;
	var max = d34.max(values.filter(function(val){ return null !== val; }));
	var scale = d34.scaleLinear().domain([0, max > 0 ? max : 1]).range([0, barWidth]);
	var svg = div.append("svg")
		.attr("width", width)
		.attr("height", height)
		.attr("class", "rcFunnel");
	labels.forEach(function(label, pos){
		var y = pos * (barHeight + gap) + 5;
		var val = values[pos];
		svg.append("text")
			.attr("x", labelWidth - 8)
			.attr("y", y + barHeight / 2)
			.attr("dy", "0.35em")
			.attr("text-anchor", "end")
			.style("font-size", "12px")
			.text(label);
		if(null === val){
			svg.append("text")
				.attr("x", labelWidth + barWidth / 2)
				.attr("y", y + barHeight / 2)
				.attr("dy", "0.35em")
				.attr("text-anchor", "middle")
				.style("font-size", "11px")
				.style("fill", "#999")
				.text("no count");
			return;
		}
		var w = scale(val);
		svg.append("rect")
			.attr("x", labelWidth + (barWidth - w) / 2)
			.attr("y", y)
			.attr("width", Math.max(w, 1))
			.attr("height", barHeight)
			.style("fill", colors[pos])
			.append("title")
				.text(label + ": " + rcFormatCount(val) + " " + countLabel);
		svg.append("text")
			.attr("x", labelWidth + barWidth + 8)
			.attr("y", y + barHeight / 2)
			.attr("dy", "0.35em")
			.style("font-size", "12px")
			.text(rcFormatCount(val) + (null !== first ? " (" + rcFormatFrac(val / first) + ")" : ""));
	});
	div.append("div")
		.style("color", "#777")
		.style("font-size", "12px")
		.text(countLabel + ", in parentheses the fraction of the first bar with a count");
}

/**@brief A row per sample or target with a bar per stage drawn on top of each other, largest first, so each row reads as a funnel
 *
 * @param rows the rows to draw, in order
 * @param field reads or an extra field
 * @param asFrac draw each stage as a fraction of the row's first stage
 * @param onClick called with a row when it's clicked
 */
function rcDrawRows(selector, stages, rows, field, asFrac, onClick){
	var div = d34.select(selector);
	div.selectAll("*").remove();
	//legend
	var legend = div.append("div").style("margin-bottom", "6px");
	stages.forEach(function(stage, pos){
		var item = legend.append("span").style("margin-right", "14px").style("white-space", "nowrap");
		item.append("span")
			.style("display", "inline-block")
			.style("width", "12px")
			.style("height", "12px")
			.style("margin-right", "4px")
			.style("vertical-align", "middle")
			.style("background", rcStageColor(pos));
		item.append("span").style("font-size", "12px").text((pos + 1) + ". " + stage);
	});
	if(0 === rows.length){
		div.append("div").text("No counts");
		return;
	}
	var rowHeight = 14;
	var gap = 3;
	var labelWidth = 230;
	var barWidth = 600;
	var textWidth = 110;
	var axisHeight = 22;
	var values = rows.map(function(row){
		var vals = rcRowValues(row, field);
		if(!asFrac){
			return vals;
		}
		var first = rcFirstValue(vals);
		return vals.map(function(val){ return null === val || null === first ? null : val / first; });
	});
	var max = asFrac ? 1 : d34.max(values, function(vals){ return d34.max(vals.filter(function(val){ return null !== val; })); });
	if(!(max > 0)){
		max = 1;
	}
	var scale = d34.scaleLinear().domain([0, max]).range([0, barWidth]);
	var scroller = div.append("div")
		.style("max-height", "600px")
		.style("overflow-y", "auto")
		.style("border", "1px solid #ddd");
	var svg = scroller.append("svg")
		.attr("width", labelWidth + barWidth + textWidth)
		.attr("height", rows.length * (rowHeight + gap) + axisHeight + 4)
		.attr("class", "rcRows");
	svg.append("g")
		.attr("transform", "translate(" + labelWidth + "," + (axisHeight - 2) + ")")
		.call(d34.axisTop(scale).ticks(6).tickFormat(d34.format(asFrac ? ".0%" : ",.0f")));
	rows.forEach(function(row, rowPos){
		var y = axisHeight + rowPos * (rowHeight + gap);
		var g = svg.append("g")
			.attr("class", "rcRow")
			.attr("transform", "translate(0," + y + ")")
			.style("cursor", "pointer")
			.on("click", function(){ onClick(row); });
		g.append("rect")
			.attr("x", 0)
			.attr("y", -1)
			.attr("width", labelWidth + barWidth + textWidth)
			.attr("height", rowHeight + 2)
			.style("fill", rowPos % 2 ? "#f7f7f7" : "#fff");
		g.append("text")
			.attr("x", labelWidth - 6)
			.attr("y", rowHeight / 2)
			.attr("dy", "0.35em")
			.attr("text-anchor", "end")
			.style("font-size", "11px")
			.text(row["name"]);
		var vals = values[rowPos];
		var raw = rcRowValues(row, field);
		//largest first so the smaller stages are drawn on top
		var order = vals.map(function(val, pos){ return pos; })
			.filter(function(pos){ return null !== vals[pos]; })
			.sort(function(a, b){ return vals[b] - vals[a] || a - b; });
		var tip = row["name"] + "\n" + stages.map(function(stage, pos){
			return stage + ": " + rcFormatCount(raw[pos]);
		}).join("\n");
		order.forEach(function(pos){
			g.append("rect")
				.attr("x", labelWidth)
				.attr("y", 0)
				.attr("width", Math.max(scale(vals[pos]), 0.5))
				.attr("height", rowHeight)
				.style("fill", rcStageColor(pos));
		});
		var first = rcFirstValue(raw);
		var last = rcLastValue(raw);
		g.append("text")
			.attr("x", labelWidth + barWidth + 6)
			.attr("y", rowHeight / 2)
			.attr("dy", "0.35em")
			.style("font-size", "11px")
			.text(null !== first && null !== last ? rcFormatFrac(last / first) + " kept" : "");
		g.append("title").text(tip);
	});
}

//the rows as an njhTable: a column per stage for the chosen count, the other counts hidden to start with
function rcTableData(data, mainCol, field){
	var stages = data["stages"];
	var fields = ["reads"].concat(data["extraFields"]);
	var colNames = [mainCol, "total_raw_count"];
	if("library_sample" === mainCol && !data["target"]){
		colNames.push("targets");
	}
	var hide = [];
	var stageCols = [];
	fields.forEach(function(countField){
		stages.forEach(function(stage, pos){
			var hasAny = data["rows"].some(function(row){ return null !== rcRowValues(row, countField)[pos]; });
			if(!hasAny){
				return;
			}
			var col = rcColName("reads" === countField ? stage : stage + "_" + countField);
			stageCols.push({col: col, field: countField, pos: pos});
			colNames.push(col);
			if(countField !== field){
				hide.push(col);
			}
		});
	});
	colNames.push("fraction_kept");
	var tab = data["rows"].map(function(row){
		var out = {};
		out[mainCol] = row["name"];
		out["total_raw_count"] = null === row["totalRaw"] ? "NA" : row["totalRaw"];
		if(colNames.indexOf("targets") >= 0){
			out["targets"] = row["targets"];
		}
		stageCols.forEach(function(stageCol){
			var val = rcRowValues(row, stageCol.field)[stageCol.pos];
			out[stageCol.col] = null === val ? "NA" : val;
		});
		var vals = rcRowValues(row, field);
		var first = rcFirstValue(vals);
		var last = rcLastValue(vals);
		out["fraction_kept"] = null === first || null === last ? "NA" : last / first;
		return out;
	});
	return {
		tab: tab,
		columnNames: colNames,
		numericColNames: colNames.filter(function(col){ return col !== mainCol; }),
		mainColName: mainCol,
		initialVisibleColumns: [],
		hideOnStartColNames: hide
	};
}

$(document).ready(function(){
	var rName = getRootName();
	var params = new URLSearchParams(window.location.search);
	addDiv("body", "topNav");
	addMainDiv("body", true);
	setHeadTitle("Read Counts by Stage");
	$("#jumboTitle").html("Read Counts by Stage");
	addPanelWithDiv("#mainContent", "rcOverview", "All Library Samples");
	addPanelWithDiv("#mainContent", "rcControls", "Counts by Stage");
	addDiv("#mainContent", "rcRowsChart");
	addDiv("#mainContent", "rcDetail");
	addPanelOnlyHead("#mainContent", "Table");
	addDiv("#mainContent", "rcTable");
	getJSON('/' + rName + '/projectsNames').then(function(projectsNames){
		createMainPageNavBar("#topNav", projectsNames["projects"]);
	}).catch(logRequestError);
	var gifLoading = prsentDivGifLoading();
	getJSON('/' + rName + '/readCountsByStage').then(function(libraries){
		var stages = libraries["stages"];
		var fields = ["reads"].concat(libraries["extraFields"]);
		var overview = d34.select("#rcOverview");
		if(0 === stages.length && 0 === libraries["rows"].length){
			overview.append("div").text("This PMO has no read counts by stage.");
			return;
		}
		overview.append("div").text(libraries["rows"].length + " library samples, " + stages.length + " stages in pipeline order: " + stages.join(" → "));
		overview.append("div").style("margin", "6px 0").append("a")
			.attr("class", "btn btn-default btn-sm")
			.attr("href", "/" + rName + "/readCountsByStageDownload")
			.attr("download", "readCountsByStage.tsv")
			.html('<i class="fa fa-download"></i> Download every count (a row per library sample, target and stage)');
		overview.append("div").attr("id", "rcOverallFunnel");
		//every library summed, the raw reads first when the PMO has them
		var overallLabels = [];
		var overallValues = [];
		var overallColors = [];
		var raws = libraries["rows"].map(function(row){ return row["totalRaw"]; }).filter(function(val){ return null !== val; });
		if(raws.length > 0){
			overallLabels.push("total_raw_count");
			overallValues.push(raws.reduce(function(a, b){ return a + b; }, 0));
			overallColors.push("#555");
		}
		stages.forEach(function(stage, pos){
			var vals = libraries["rows"].map(function(row){ return row["reads"][pos]; }).filter(function(val){ return null !== val; });
			overallLabels.push(stage);
			overallValues.push(vals.length > 0 ? vals.reduce(function(a, b){ return a + b; }, 0) : null);
			overallColors.push(rcStageColor(pos));
		});
		rcDrawFunnel("#rcOverallFunnel", "Reads summed over every library sample and target", overallLabels, overallValues, overallColors, "reads");

		//controls
		var controls = d34.select("#rcControls").append("div").attr("class", "form-inline");
		var addSelect = function(label, id, options){
			var group = controls.append("div").attr("class", "form-group").style("margin-right", "14px");
			group.append("label").attr("for", id).style("margin-right", "4px").text(label);
			var select = group.append("select").attr("id", id).attr("class", "form-control input-sm");
			options.forEach(function(opt){
				select.append("option").attr("value", opt[0]).text(opt[1]);
			});
			return select;
		};
		var viewSelect = addSelect("Show", "rcView", [["all", "every library sample"], ["target", "one target across samples"], ["sample", "one library sample across targets"]]);
		var nameGroup = controls.append("div").attr("class", "form-group").style("margin-right", "14px");
		var nameInput = nameGroup.append("input")
			.attr("id", "rcName")
			.attr("class", "form-control input-sm")
			.attr("list", "rcNameOptions")
			.attr("placeholder", "type to search")
			.style("width", "260px");
		var nameOptions = nameGroup.append("datalist").attr("id", "rcNameOptions");
		var fieldSelect = addSelect("Count", "rcField", fields.map(function(field){ return [field, field]; }));
		var scaleSelect = addSelect("Scale", "rcScale", [["counts", "counts"], ["frac", "fraction of first stage"]]);
		var sortSelect = addSelect("Sort by", "rcSort", [["name", "name"], ["first", "first stage"], ["last", "last stage"], ["kept", "fraction kept"]]);
		var message = d34.select("#rcControls").append("div").style("margin-top", "6px").style("color", "#777");

		//every target with counts, including those without haplotypes
		var targetNames = libraries["targetNames"];
		var sampleNames = libraries["rows"].map(function(row){ return row["name"]; });

		var current = null; //{view, name, data}
		var detailName = params.get("target") && params.get("sample") ? params.get("sample") : null;

		function sortedRows(rows){
			var field = fieldSelect.property("value");
			var sortBy = sortSelect.property("value");
			var ret = rows.slice();
			var key = function(row){
				var vals = rcRowValues(row, field);
				if("first" === sortBy){
					return rcFirstValue(vals);
				}
				if("last" === sortBy){
					return rcLastValue(vals);
				}
				var first = rcFirstValue(vals);
				var last = rcLastValue(vals);
				return null === first || null === last ? null : last / first;
			};
			if("name" === sortBy){
				return ret;
			}
			ret.sort(function(a, b){
				var ka = key(a);
				var kb = key(b);
				if(null === ka){ return null === kb ? 0 : 1; }
				if(null === kb){ return -1; }
				return kb - ka;
			});
			return ret;
		}

		function drawDetail(row){
			if(null === row){
				d34.select("#rcDetail").selectAll("*").remove();
				return;
			}
			var field = fieldSelect.property("value");
			var title = "all" === current.view ? row["name"] + ", summed over its targets"
				: ("target" === current.view ? row["name"] + " in " + current.name : current.name + " in " + row["name"]);
			var labels = [];
			var values = [];
			var colors = [];
			if("reads" === field && null !== row["totalRaw"] && "all" === current.view){
				labels.push("total_raw_count");
				values.push(row["totalRaw"]);
				colors.push("#555");
			}
			rcRowValues(row, field).forEach(function(val, pos){
				labels.push(stages[pos]);
				values.push(val);
				colors.push(rcStageColor(pos));
			});
			rcDrawFunnel("#rcDetail", title, labels, values, colors, field);
			var links = d34.select("#rcDetail").append("div").style("margin-top", "4px");
			var sample = "target" === current.view || "all" === current.view ? row["name"] : current.name;
			var target = "target" === current.view ? current.name : ("sample" === current.view ? row["name"] : null);
			if(target){
				links.append("a").attr("href", "/" + rName + "/mainProjectPage/" + encodeURIComponent(target)).style("margin-right", "12px").text("haplotypes for " + target);
				links.append("a").attr("href", "/" + rName + "/sampleMainPage/" + encodeURIComponent(target) + "/" + encodeURIComponent(sample)).style("margin-right", "12px").text("haplotypes for " + sample + " in " + target);
			}
			links.append("a").attr("href", "/" + rName + "/sampleAcrossTargetsPage/" + encodeURIComponent(sample)).text(sample + " across all targets");
		}

		function draw(){
			var field = fieldSelect.property("value");
			var rows = sortedRows(current.data["rows"]);
			rcDrawRows("#rcRowsChart", stages, rows, field, "frac" === scaleSelect.property("value"), function(row){
				drawDetail(row);
				$("#rcDetail").scrollView(60, 300);
			});
			var detailRow = null;
			if(null !== detailName){
				detailRow = current.data["rows"].find(function(row){ return row["name"] === detailName; }) || null;
			}
			drawDetail(detailRow);
			var mainCol = "sample" === current.view ? "target" : "library_sample";
			d34.select("#rcTable").selectAll("*").remove();
			var stub = "readCountsByStage" + ("all" === current.view ? "" : "_" + current.name).replace(/[^A-Za-z0-9_.-]/g, "_");
			new njhTable("#rcTable", rcTableData(current.data, mainCol, field), stub, false);
		}

		function load(){
			var view = viewSelect.property("value");
			var name = nameInput.property("value").trim();
			nameOptions.selectAll("option").remove();
			nameGroup.style("display", "all" === view ? "none" : null);
			var setOptions = function(names){
				nameOptions.selectAll("option").data(names).enter().append("option").attr("value", function(d){ return d; });
			};
			message.text("");
			if("all" === view){
				current = {view: view, name: "", data: libraries};
				message.text("Each library sample's counts summed over its targets, click a row for its funnel.");
				draw();
				return Promise.resolve();
			}
			if("sample" === view){
				setOptions(sampleNames);
				if(sampleNames.indexOf(name) < 0){
					message.text("Choose a library sample.");
					return Promise.resolve();
				}
			}
			var url = "target" === view ? '/' + rName + '/readCountsByStageTarget/' + encodeURIComponent(name)
				: '/' + rName + '/readCountsByStageSample/' + encodeURIComponent(name);
			if("target" === view){
				setOptions(targetNames);
				if(targetNames.indexOf(name) < 0){
					message.text("Choose a target.");
					return Promise.resolve();
				}
			}
			var chosen = getJSON(url);
			return chosen.then(function(data){
				if(null === data){
					return;
				}
				current = {view: view, name: name, data: data};
				message.text(("target" === view ? "The library samples with counts for " + name : "The targets with counts for " + name)
					+ " (" + data["rows"].length + "), click a row for its funnel.");
				draw();
			}).catch(function(err){
				message.text("No read counts by stage for " + name);
				d34.select("#rcRowsChart").selectAll("*").remove();
				d34.select("#rcDetail").selectAll("*").remove();
				d34.select("#rcTable").selectAll("*").remove();
			});
		}

		//start from the url, ?target=, ?sample= or both
		if(params.get("target")){
			viewSelect.property("value", "target");
			nameInput.property("value", params.get("target"));
		}else if(params.get("sample")){
			viewSelect.property("value", "sample");
			nameInput.property("value", params.get("sample"));
		}
		viewSelect.on("change", function(){
			nameInput.property("value", "");
			detailName = null;
			load();
		});
		nameInput.on("change", function(){
			detailName = null;
			load();
		});
		[fieldSelect, scaleSelect, sortSelect].forEach(function(select){
			select.on("change", function(){
				if(null !== current){
					draw();
				}
			});
		});
		return load();
	}).catch(logRequestError).then(function(){
		removeAllDivGifLoading();
	});
});
