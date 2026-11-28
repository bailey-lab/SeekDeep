//
// SeekDeep - A library for analyzing amplicon sequence data
// Copyright (C) 2012-2016 Nicholas Hathaway <nicholas.hathaway@umassmed.edu>,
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
function createProjectNavBarSkeleton(wrappingNavSelector, names){
	//get rootName
	var rName = getRootName();
	var projectName = names["projectName"];
	addFixedTopNavSkeleton(wrappingNavSelector, "SeekDeep", "mainNav", "projectNav");
 	addNavLink("#mainNav", "Home", "/" + rName, "#siteHomeLink");
	addNavDrop("#mainNav", "Targets", "projectDrop");
	addNavLink("#mainNav", projectName, "/" + rName + "/mainProjectPage/"+ projectName, "projectHomeLink", true);
	addNavDrop("#projectNav", "Groups", "groupsDrop");
	addNavDrop("#projectNav", "Samples", "samplesDrop");
	addCountsNav("#mainNav", "#projectNav");
}

//names should have fields should have at least projectName and possibly groupName,sampName
//names should also have array fields projectNames, groupNames, sampNames
function populateProjectNavBar(wrappingNavSelector, names){
	//get rootName
	var rName = getRootName();
   	//get project names
	var projectName = names["shortName"];
	var projectsNames = names["projects"];
	var projLinkPre = "/" + rName + "/mainProjectPage/";
	//get group names
	var groupName = (names.hasOwnProperty("groupName")) ?   names["groupName"] : "";
	var groupNames = names["groups"];
    var linkPreGroup = "/" + rName + "/groupInfoPage/" + projectName + "/";
	//get sample names
    var sampName = (names.hasOwnProperty("sampleName")) ?   names["sampleName"] : "";
	var sampNames = names["samples"];
    var linkPreSample = "/" + rName + "/sampleMainPage/" + projectName + "/";
	
    d3.select("#projectDrop")
		.selectAll("li")
		.data(projectsNames)
		.enter()
			.append("li")
				.attr("class", function(d){
					if(d == projectName){
						return "active";
					}else{
						return "";
					}
				})
			.append("a")
				.attr("href", function(d){ return projLinkPre + d;})
				.text(function(d){return d;});
    
	d3.select("#groupsDrop")
		.selectAll("li")
		.data(groupNames)
		.enter()
			.append("li")
				.attr("class", function(d){
					if(d == groupName){
						return "active";
					}else{
						return "";
					}
				})
			.append("a")
				.attr("href",function(d){return linkPreGroup + d;} )
				.text(function(d){return d;});
    
	d3.select("#samplesDrop")
		.selectAll("li")
		.data(sampNames)
		.enter()
			.append("li")
				.attr("class", function(d){
					if(d == sampName){
						return "active";
					}else{
						return "";
					}
				})
			.append("a")
				.attr("href",function(d){return linkPreSample + d;} )
				.text(function(d, i){return sampNames[i];});
}


function createProjectNavBar(wrappingNavSelector, names){
	createProjectNavBarSkeleton(wrappingNavSelector, names);
	populateProjectNavBar(wrappingNavSelector, names);
}



function createMainPageNavBarSkeleton(wrappingNavSelector){
	var rName = getRootName();
	addFixedTopNavSkeleton(wrappingNavSelector, "SeekDeep", "mainNav", "projectNav");
 	addNavLink("#mainNav", "Home", "/" + rName, "#siteHomeLink");
	addNavDrop("#mainNav", "Targets", "projectDrop");
	addCountsNav("#mainNav", "#projectNav");
}

function populateMainPageNavBar(wrappingNavSelector, projectsNames){
	var rName = getRootName();
	var projLinkPre = "/" + rName + "/mainProjectPage/";
    d3.select("#projectDrop")
		.selectAll("li")
		.data(projectsNames)
		.enter()
			.append("li")
			.append("a")
				.attr("href", function(d){ return projLinkPre + d;})
				.text(function(d){return d;});
}


function createMainPageNavBar(wrappingNavSelector, projectsNames){
	createMainPageNavBarSkeleton(wrappingNavSelector);
	populateMainPageNavBar(wrappingNavSelector, projectsNames);
}

function getNameUrls(projectName){
	var rName = getRootName();
	var infoUrls = ["/" + rName + "/projectsNames/"];
	infoUrls.push("/" + rName + "/projectName/" + projectName);
	infoUrls.push("/" + rName + "/sampleNames/" + projectName);
	infoUrls.push("/" + rName + "/getGroupNames/" + projectName)
	return infoUrls;
}



//what fractions come from (reads or umis) and whether there are read counts by stage, fetched once per page
var pmvCountsInfoPromise = null;
function getCountsInfo(){
	if(null === pmvCountsInfoPromise){
		pmvCountsInfoPromise = getJSON("/" + getRootName() + "/countsInfo");
	}
	return pmvCountsInfoPromise;
}

//choose reads or umis for fractions, kept in a cookie the server reads on every request
function setCountChoice(cookie, count){
	document.cookie = cookie + "=" + count + "; path=/" + getRootName() + "; max-age=31536000; SameSite=Lax";
	window.location.reload();
}

//a Read Counts link when the PMO has read counts by stage, and a reads/UMIs switch when every haplotype has UMIs
function addCountsNav(leftNavSelector, rightNavSelector){
	getCountsInfo().then(function(info){
		if(info["hasReadCountsByStage"]){
			addNavLink(leftNavSelector, "Read Counts", "/" + getRootName() + "/readCountsPage", "readCountsLink",
				window.location.pathname.indexOf("/readCountsPage") >= 0);
		}
		if(!info["hasUmis"]){
			return;
		}
		var item = d3.select(rightNavSelector).append("li")
			.attr("title", "What within sample fractions, the haplotype rainbow, sample distances and other derived values are calculated from. Defaults to UMIs.")
			.style("padding", "8px 10px");
		item.append("span")
			.style("margin-right", "6px")
			.style("color", "#777")
			.text("Fractions from");
		var group = item.append("div")
			.attr("class", "btn-group btn-group-sm")
			.attr("role", "group");
		[["umis", "UMIs"], ["reads", "Reads"]].forEach(function(choice){
			group.append("button")
				.attr("type", "button")
				.attr("class", "btn " + (choice[0] === info["count"] ? "btn-primary active" : "btn-default"))
				.attr("id", "countChoice_" + choice[0])
				.text(choice[1])
				.on("click", function(){
					if(choice[0] !== info["count"]){
						setCountChoice(info["cookie"], choice[0]);
					}
				});
		});
	}).catch(logRequestError);
}

//a link to the read counts by stage page for a target, a sample or both, when the PMO has them
function addReadCountsLink(selector, target, sample){
	getCountsInfo().then(function(info){
		if(!info["hasReadCountsByStage"]){
			return;
		}
		var pars = [];
		if(target){
			pars.push("target=" + encodeURIComponent(target));
		}
		if(sample){
			pars.push("sample=" + encodeURIComponent(sample));
		}
		d3.select(selector).append("div").append("a")
			.attr("href", "/" + getRootName() + "/readCountsPage" + (pars.length > 0 ? "?" + pars.join("&") : ""))
			.text("See read counts by stage" + (target ? " for " + target : "") + (sample ? (target ? " in " : " for ") + sample : ""));
	}).catch(logRequestError);
}

//the columns shown when hovering over the sample chart, with the UMI count next to the read count when there is one
function sampleChartHoverCols(tableData, cols){
	var ret = cols.slice();
	if(tableData["columnNames"].indexOf("c_UmiCnt") >= 0 && ret.indexOf("c_ReadCnt") >= 0){
		ret.splice(ret.indexOf("c_ReadCnt") + 1, 0, "c_UmiCnt");
	}
	return ret;
}
