# Cloud OPeNDAP

GES DISC provides customized subsetting services for most of our data collections. One of these services is the [Open-source Project for a Network Data Access Protocol](opendap.org/about), referred to as OPeNDAP. NASA Earthdata is implementing a [unified OPeNDAP server hosted inside the AWS cloud](https://opendap.earthdata.nasa.gov/) , or **Cloud OPeNDAP**, which offers optimized data access for the public. The transition to Cloud OPeNDAP will be smooth, but a few changes will be noticeable which may affect users' workflows that utilize certain programming languages or software clients. Below we describe these changes to familiarize users with the Cloud OPeNDAP service.

## What is OPeNDAP?
OPeNDAP is a server-based system that allows users to subset, aggregate, download, and analyze metadata on remote data files, referred to as "granules." Granules are accessed with URLs and the data can be downloaded with numerous software clients and desktop tools. These URLs can be manipulated to select variables and subset dimensions. Using Cloud OPeNDAP, users can access and generate these links. Users must create a free Earthdata account to access cloud OPeNDAP-enabled granules using [this guide](https://urs.earthdata.nasa.gov/documentation/for_users/how_to_register).

## What's New?
1. OPeNDAP servers have traditionally been hosted locally (on-premises) at each [Distributed Active Archive Center (DAAC)](https://www.earthdata.nasa.gov/centers). With Cloud OPeNDAP, all OPeNDAP-enabled granules from all DAACs are accessible under the same parent domain.

> ***Important note***: GES DISC on-premises OPeNDAP servers will continue to be maintained as long as possible to allow users to adapt to the changes.

2. Cloud OPeNDAP-enabled granules have a different URL syntax than on-premises OPeNDAP granules. The granule URLs from on-premises servers reflect the organization of the local file directory system, but Cloud OPeNDAP-enabled granule URLs are organized using the [Content Metadata Repository (CMR)](https://cmr.earthdata.nasa.gov/search) collection [Concept ID](https://cmr.earthdata.nasa.gov/search/site/docs/search/api.html#c-concept-id) plus the dataset short name and version (Figures 1, 2).

![../images/CloudOpendap_Fig1.png](https://raw.githubusercontent.com/nasa/gesdisc-tutorials/refs/heads/284-add-cloud-opendap-guidance-to-user-guidance-folder/images/CloudOpendap_Fig1.png)
> *Figure 1: A diagram illustrating the structure of Cloud OPeNDAP links, using a M2T1NXSLV.5.12.4 granule as an example.*
>


![../images/CloudOpendap_Fig2.png](https://raw.githubusercontent.com/nasa/gesdisc-tutorials/refs/heads/284-add-cloud-opendap-guidance-to-user-guidance-folder/images/CloudOpendap_Fig2.png)
> *Figure 2: Click on the cloud icon to find the CMR Concept ID for the Cloud-Enabled M2T1NXSLV_5.12.4 dataset.*
>


3. Cloud OPeNDAP uses different constraint expressions in URLs for subsetting and downloading selected variables. These differences are as follows:

* On-Premises OPeNDAP Granule Subset URL: ...19800101.nc4.**nc4**?*T2M,T2MDEW* 
* Cloud OPeNDAP-enabled Granule Subset URL: ...19800101.nc4.**dap.nc4**?*dap4.ce=/T2M;/T2MDEW*

> The regular text represents a partial granule name with the file format extension, the **bold** text represents the OPeNDAP action to download the subset in NetCDF4 format, and the *italicized* text represents the constraint expressions used to subset two variables (T2M and T2MDEW are from a [M2T1NXSLV.5.12.4](https://doi.org/10.5067/VJAFPLI1CSIV) granule).  
>  

4. The directory trees and catalogs for OPeNDAP and THREDDS are not available in the Cloud. Tools that exploit these resources, such as Panoply and IDV, will not be able to browse through catalogs. Remote data access will continue to work for individual granule URLs.
   
5. GES DISC utilizes customized configurations for our on-premises OPeNDAP servers to enable dataset-specific modifications, whereas Cloud OPeNDAP is an enterprise service designed to be consistent across all data products.

6. Cloud OPeNDAP gets the metadata it needs from the cloud-hosted [DMR++ sidecar file](https://opendap.github.io/DMRpp-wiki/DMRpp.html), whereas on-premises OPeNDAP retrieves metadata from a local filesystem.  

7.  Some GES DISC on-premises servers are running older versions of the OPeNDAP software.  
    

## How can I access Cloud OPeNDAP granules?

There are several ways of accessing Cloud OPeNDAP granules.

### Data Access Tool on Earthdata Website

For users that wish to generate multiple Cloud OPeNDAP links with subset constraints, the Data Access Tool on the Earthdata website (Figure 3) offers a subsetting service where users can input customized spatiotemporal filtering to generate a list of Cloud OPeNDAP subset URLs (Figure 4). 

![../images/CloudOpendap_Fig3.png](https://raw.githubusercontent.com/nasa/gesdisc-tutorials/refs/heads/284-add-cloud-opendap-guidance-to-user-guidance-folder/images/CloudOpendap_Fig3.png)
> *Figure 3: Data Access Tool, showing the "OPeNDAP URL" option for the M2T1NXSLV.5.12.4 dataset.*
>
![../images/CloudOpendap_Fig4.png](https://raw.githubusercontent.com/nasa/gesdisc-tutorials/refs/heads/284-add-cloud-opendap-guidance-to-user-guidance-folder/images/CloudOpendap_Fig4.png)
> *Figure 4: Data Access Tool results page, showing Cloud OPeNDAP links for the M2T1NXSLV.5.12.4 dataset, subsetted for the 2-meter_air_temperature varible over the global extent between 1980-01-01 and 1980-01-02. Note the syntax of the links includes the collection name, the granule name, constraint expression, and the download format extension.*
>


### CMR Virtual Directory

The CMR offers a virtual directory of all granules for every data collection. The granules are sorted temporally and organized into subdirectories by year, month, and day. To find links to the virtual directories for GES DISC datasets, users can visit the [CMR Search Provider Holdings Directory for GES DISC](https://cmr.earthdata.nasa.gov/search/site/collections/directory/GES_DISC/gov.nasa.eosdis) , where various collections, short names, versions, and links to their corresponding CMR Virtual Directory landing pages are listed (Figures 5, 6).

![../images/CloudOpendap_Fig5.png](https://raw.githubusercontent.com/nasa/gesdisc-tutorials/refs/heads/284-add-cloud-opendap-guidance-to-user-guidance-folder/images/CloudOpendap_Fig5.png)

> *Figure 5: The [CMR Search Provider Holdings Directory for GES DISC](https://cmr.earthdata.nasa.gov/search/site/collections/directory/GES_DISC/gov.nasa.eosdis)* *, where a table for all of the EOSDIS holdings for GES DISC are listed by collection, short name, and version. Links to the CMR Virtual Directory landing pages for the first four collections are highlighted in the red box.* 

>  

![../images/CloudOpendap_Fig6.png](https://raw.githubusercontent.com/nasa/gesdisc-tutorials/refs/heads/284-add-cloud-opendap-guidance-to-user-guidance-folder/images/CloudOpendap_Fig6.png)

> *Figure 6: A section of the Provider Holdings Directory page for GES DISC, as in Figure 5, highlighting the M2T1NXSLV.5.12.4 collection used as an example in this document.*

 

When the "Browse Granules" link is selected, users are taken to the CMR Virtual Directory. Users can click through and navigate to their desired granule, leading them to a page with links to download the granule or load the OPeNDAP Data Request Form (Figure 7\) .

 

![../images/CloudOpendap_Fig7.png](https://raw.githubusercontent.com/nasa/gesdisc-tutorials/refs/heads/284-add-cloud-opendap-guidance-to-user-guidance-folder/images/CloudOpendap_Fig7.png)

> *Figure 7: A CMR Virtual Directory landing page, showing a link to the M2T1NXSLV.5.12.4 from 1980-01-01 and links to its Cloud OPeNDAP-enabled Data Request Form.*

>  

### OPeNDAP Data Request Web Form

Each granule has a request web form, which provides a user interface for selecting variables, choosing a download encoding format, adjusting array subscripts, and then copying the data URL or clicking on the ***Get Data*** button to download the subset. An example of the web form is in Figure 8\.  
 

![../images/CloudOpendap_Fig8.png](https://raw.githubusercontent.com/nasa/gesdisc-tutorials/refs/heads/284-add-cloud-opendap-guidance-to-user-guidance-folder/images/CloudOpendap_Fig8.png)

> *Figure 8: Data Request Form for a Cloud OPeNDAP-enabled M2T1NXSLV.5.12.4 granule.*

> > > > >  

## Differences between On-Premises and Cloud OPeNDAP

The users of OPeNDAP will encounter changes as GES DISC transitions data collections to the Earthdata Cloud. This document explains the differences between the on-premises and cloud OPeNDAP servers in the context of these broad topics: DAP2 and DAP4 protocols, variable naming conventions, group hierarchies, modern data types, and downloaded data formats. Each of these topics are addressed in the Quick Summary and explained in more detail in the paragraphs below. 

### Quick Summary

* As users adjust their workflows to work with Cloud OPeNDAP, we advise also transitioning from the DAP2 protocol to DAP4 for best results. Instructing software tools to use DAP4 is accomplished simply by changing the protocol of the granule's OPeNDAP URL from `https://` to `dap4://`.  
* Names of variables in group hierarchies look different because groups are flattened or hidden by on-premises OPeNDAP, but they are preserved in Cloud OPeNDAP.  
* Use the DAP4 protocol for granules with group hierarchies to avoid flattened variable names. Some grouped datasets in HDF5 format require DAP4.  
* Modern data types require the use of the DAP4 protocol because they cannot be represented in DAP2.  
* Attempting to download DAP2-incompatible objects encoded as a NetCDF-3 file will return a 400 ERROR return code. The solution is to ask for a different encoding: “Download as NetCDF-4”.

 

#### DAP2 and DAP4 Protocols 

Data hosted on OPeNDAP servers can be accessed using both of OPeNDAP's Data Access Protocols: [DAP2 and DAP4](https://opendap.github.io/dap4-specification/DAP4.html) . DAP4 is an extension of DAP2 that includes support for dataset groups and new atomic data types.

A helpful way to view the differences between DAP2 and DAP4 is to compare the OPeNDAP Data Request Forms -- web pages that provide a visual inspection of the data file’s contents and the option to download variables of interest. The OPeNDAP Data Requests Forms indicate what protocol is being accessed with a “DAP2 Data Request Form” or “DAP4 Data Request Form” at the top of each web page.

* To view the DAP2 Request Form, append `.html` to the granule's OPeNDAP URL, e.g.: [https\://opendap.earthdata.nasa.gov/collections/C1276812863-GES\_DISC/granules/M2T1NXSLV.5.12.4%3AMERRA2\_100.tavg1\_2d\_slv\_Nx.19800101.nc4.html](https://opendap.earthdata.nasa.gov/collections/C1276812863-GES_DISC/granules/M2T1NXSLV.5.12.4%3AMERRA2_100.tavg1_2d_slv_Nx.19800101.nc4.html)  
* To view the DAP4 Request Form, append `.dmr.html` to the granule's OPeNDAP URL, e.g.: [https\://opendap.earthdata.nasa.gov/collections/C1276812863-GES\_DISC/granules/M2T1NXSLV.5.12.4%3AMERRA2\_100.tavg1\_2d\_slv\_Nx.19800101.nc4.dmr.html](https://opendap.earthdata.nasa.gov/collections/C1276812863-GES_DISC/granules/M2T1NXSLV.5.12.4%3AMERRA2_100.tavg1_2d_slv_Nx.19800101.nc4.dmr.html)

Another way to view the differences between DAP2 and DAP4 protocols is using a software-based approach to retrieve the granule's metadata in a machine-readable XML (Extensible Markup Language) format.

* To view DAP2 metadata, append `.ddx` to the granule's OPeNDAP URL, e.g.: [https\://opendap.earthdata.nasa.gov/collections/C1276812863-GES\_DISC/granules/M2T1NXSLV.5.12.4%3AMERRA2\_100.tavg1\_2d\_slv\_Nx.19800101.nc4.ddx](https://opendap.earthdata.nasa.gov/collections/C1276812863-GES_DISC/granules/M2T1NXSLV.5.12.4%3AMERRA2_100.tavg1_2d_slv_Nx.19800101.nc4.ddx)  
* To view DAP4 metadata, append `.dmr.xml` to the granule's OPeNDAP URL, e.g.: [https\://opendap.earthdata.nasa.gov/collections/C1276812863-GES\_DISC/granules/M2T1NXSLV.5.12.4%3AMERRA2\_100.tavg1\_2d\_slv\_Nx.19800101.nc4.dmr.xml](https://opendap.earthdata.nasa.gov/collections/C1276812863-GES_DISC/granules/M2T1NXSLV.5.12.4%3AMERRA2_100.tavg1_2d_slv_Nx.19800101.nc4.dmr.xml)

As users adjust their workflows to work with Cloud OPeNDAP, we advise them to also transition from the DAP2 protocol to DAP4 for best results. DAP4 exhibits backward compatibility that is sufficient to enable gradual transitioning, and most of the common software tools for viewing and accessing data via OPeNDAP already support DAP4. Instructing software tools to use DAP4 is accomplished simply by changing the protocol of the granule’s OPeNDAP URL from `https://` to `dap4://`.

 

#### Variable Name Differences Between On-Premises and Cloud OPeNDAP

Because of variations in the on-premises and Cloud OPeNDAP server configurations, variable names in group hierarchies do not exactly match. Group hierarchies are flattened or hidden by on-premises OPeNDAP, but are preserved in Cloud OPeNDAP. The table below contains representative examples of variable names as they appear in on-premises OPeNDAP, with groups flattened and/or hidden, and as they appear in Cloud OPeNDAP with their full path. When groups are flattened, each slash (`/`) that indicates a directory level is replaced with an underscore (`\_`). When groups are hidden, the variable name appears without its full path. Users should be assured that the underlying variable data remains the same.

***Note:*** In general, variable names should not begin with a leading slash `/`. The exception to this rule is when they appear in an OPeNDAP DAP4 constraint expression.

| Products | On-Premises OPeNDAP Variable Names | Cloud OPeNDAP Variable Names |
| :---- | :---- | :---- |
|Shortname: `OCO2_L2_Lite_FP`<br> Version: `11.2r`<br> Format: `netCDF4`<br> Groups: `Flattened` | `xco2`<br> `xco2_quality_flag`<br> `Preprocessors_xco2_strong_idp`<br> `Preprocessors_xco2_weak_idp`<br> `Retrieval_xco2_raw` | `/xco2`<br> `/xco2_quality_flag`<br> `/Preprocessors/xco2_strong_idp`<br> `/Preprocessors/xco2_weak_idp`<br> `/Retrieval/xco2_raw` |
|Shortname: `GPM_3IMERGHH`<br> Version: `07`<br> Format: `HDF5`<br> Groups: `Hidden` | `precipitation`<br> `precipitationQualityIndex`<br> `MWprecipitation`<br> `IRprecipitation` | `/Grid/precipitation`<br> `/Grid/precipitationQualityIndex`<br> `/Grid/Intermediate/MWprecipitation`<br> `/Grid/Intermediate/IRprecipitation` |
|Shortname: `ML2T`<br> Version: `005`<br> Format: `HDFEOS5`<br> Groups: `Flattened and Hidden` | `Temperature_L2gpValue`<br> `Temperature_APriori_L2gpValue`<br> `WMOTPPressure_L2gpValue` | `/HDFEOS/SWATHS/Temperature/Data_Fields/L2gpValue`<br> `/HDFEOS/SWATHS/Temperature_APriori/Data_Fields/L2gpValue`<br> `/HDFEOS/SWATHS/WMOTPPressure/Data_Fields/L2gpValue` |

> *Table 1: Examples of how the names of variables appear when the Group hierarchy is flattened and/or hidden by the on-premises OPeNDAP server. Cloud OPeNDAP preserves the variable's full path.*

#### Group Hierarchies are Flattened with DAP2 but are Preserved with DAP4

Cloud OPeNDAP preserves group hierarchies, but when users try to access them using the DAP2 protocol (i.e. with `https://`), the service will return variables with their flattened names. When groups are flattened, each slash (`/`) that indicates a directory level is replaced with an underscore (`\_`). To retain the group hierarchy, it is necessary to use the DAP4 protocol (i.e. with `dap4://`). The table below contains examples of variable names in group hierarchies and how they appear when accessed using DAP2 and DAP4.

| OPeNDAP Protocol | ML2T\_005 Variable Names (flattened names use `\_` instead of `/`) |
| :---- | :---- |
| **DAP2:** `https://`url.text | `HDFEOS_SWATHS_Temperature_Data_Fields_L2gpValue`<br> `HDFEOS_SWATHS_Temperature_APriori_Data_Fields_L2gpValue`<br> `HDFEOS_SWATHS_WMOTPPressure_Data_Fields_L2gpValue` |
| **DAP4:** `dap4://`url.text   | `/HDFEOS/SWATHS/Temperature/Data_Fields/L2gpValue`<br> `/HDFEOS/SWATHS/Temperature_APriori/Data_Fields/L2gpValue`<br> `/HDFEOS/SWATHS/WMOTPPressure/Data_Fields/L2gpValue` |

> *Table 2: Examples of variable names in group hierarchies and how they appear when accessed using DAP2 and DAP4 protocols.*

**Important Note:** Using the DAP2 protocol (`https://`) to access Cloud OPeNDAP datasets with group hierarchies may fail due to a [bug in the NetCDF-C library](https://github.com/Unidata/netcdf-c/issues/3130) . In this case, the error response from OPeNDAP will contain the message: `NetCDF: Name contains illegal characters`.

Users can resolve this error by requesting a DAP4 data model instead of DAP2. When using a specific DAP client such as PyDAP, or any of the tools that rely on the NetCDF libraries, instruct the software to use DAP4 by changing the protocol of the OPeNDAP URL from `https://` to `dap4://`.

 

#### Modern Data Types require DAP4 Because They Cannot Be Represented in DAP2

When users try to access granules containing modern data types (e.g., int8, uint8, int64, compound, float(\*) *(a variable length array)*), from Cloud OPeNDAP using DAP2 with the `https://` protocol, the service will return an error response that includes this information: `ERROR: You have asked this service to utilize the DAP2 data model to process your request. Unfortunately the requested dataset contains data types that cannot be represented in DAP2.`

Users can resolve this error by requesting a DAP4 data model instead of DAP2. When using a specific DAP client such as PyDAP, or any of the tools that rely on the NetCDF libraries, instruct the software to use DAP4 by changing the protocol of the OPeNDAP URL from `https://` to `dap4://`.

***Note:*** Because of their configuration, on-premises OPeNDAP servers will either cast the modern data types as something that is DAP2-compatible (e.g., show an 8-bit integer as a 16-bit integer), or ignore them completely, as is the case with variable-length float data.

 

#### DAP2-Incompatible Objects Cannot Be Converted to NetCDF-3 Format

The OPeNDAP action "Download as NetCDF-3" will not work for data objects that require DAP4. Look for a button on the Cloud OPeNDAP Data Request Form like this: ![][image8]

Click on the button to see a message like this that provides a list of the objects in the file that cannot be represented in a NetCDF-3 file:
```
This dataset contains variables/attributes whose data types are not compatible with the NetCDF-3 data model. If your request includes any of these incompatible variables or attributes and you choose the “NetCDF-3” download encoding, your request will FAIL.

\---:---:—:---:---:—:---:---:—:---:---:---:---:—:---:---:—:---:---

NetCDF-3 incompatible variables/attributes inventory:

UInt64 sounding\_id

UInt64 missing\_value (attribute)

*...(remaining variable/attribute names snipped)*

Group Preprocessors

Group Meteorology

*...(remaining Group names snipped)*

```

Attempting to download DAP2-incompatible objects encoded as a NetCDF-3 file will return a message similar to the one above with a 400 ERROR return code. ***The solution is to ask for a different encoding: "Download as NetCDF-4".***

### Additional Resources:

To view a table of all enabled collections, please visit the table inside the [How to Search and Load Cloud OPeNDAP Collections Using Python]([https://disc.gsfc.nasa.gov/information/howto?title=How%20to%20Search%20and%20Load%20GES%20DISC%20Cloud%20OPeNDAP%20Collections%20Using%20Python](https://www.earthdata.nasa.gov/learn/tutorials/search-load-cloud-opendap-collections-using-python)) tutorial linked [here](https://lb.gesdisc.eosdis.nasa.gov/meditor/notebookviewer/?notebookUrl=https://github.com/nasa/gesdisc-tutorials/blob/main/notebooks/How_to_Search_and_Load_Cloud_OPeNDAP.ipynb#enabled-collections-table). 

* [NASA OPeNDAP in the Cloud](https://opendap.earthdata.nasa.gov/)   
* [OPeNDAP Data Access Client Tutorials](https://opendap.github.io/documentation/tutorials/DataAccessTutorials.html)   
* [NASA EOSDIS Earthdata Cloud Evolution](https://earthdata.nasa.gov/eosdis/cloud-evolution)

### Questions

For any questions please reach out to [Earthdata Support](mailto:earthdata-support@nasa.gov) or on the [Earthdata Forum](https://forum.earthdata.nasa.gov/).
