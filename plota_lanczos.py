#!/home/nlaureanti/anaconda3/bin/python3.7



def main():

############################################################################################ 
    fname0='input.lanczos.nc'
    fname1 = 'output.lanczos_filtered.nc'
    units_str='days since 1948-01-01 00:00:00'
############################################################################################    
    
    original_ma = xr.open_dataarray(fname0)  
    print(original_ma)
    t = original_ma.time.values
    lon = original_ma.longitude.values
    lat = original_ma.latitude.values
    print('time :', t) 
    
    lon=np.linspace(0,360,len(lon))
    lat=np.linspace(-90,90,len(lat))
     
    filtered = xr.open_dataset(fname1)['bandpass']
    t1=original_ma.time.values
    print(filtered)
#           
    y=40;x=60
    print(f"y={y}; x={x} lat={lat[y]} lon={lon[x]}")
    plota_campo_2D(lon,lat,original_ma.isel(time=0),lon[x],lat[y],
                niveis=np.linspace(-3,3,14),
                figname='filter-10-90days_loc.png')
    
    # plot the PPT time series and both filtered versions
    t_vetor=[]
    [t_vetor.append(int(i)) for i in t]
    t_axis=[num2date(dt,units=units_str,calendar='gregorian').strftime("%d/%m/%Y") for dt in t_vetor]
    
    t_vetor0=[]
    [t_vetor0.append(int(i)) for i in t1]   
    t_axis1=[num2date(dt,units=units_str,calendar='gregorian').strftime("%d/%m/%Y") for dt in t_vetor0]
    
    
    fig = plt.figure(figsize=(14, 10))
    ax = fig.add_subplot(111)  
    ax.plot(t_axis,original_ma.data[:,y,x], color='k', linewidth=2., linestyle='-', alpha=1., label='original')   
    ax.plot(t_axis1,filtered.data[:,y,x], color='b', linewidth=2., linestyle='-', alpha=.7, label='filtered')

    plt.title(f"""Series for lat={lat[y]} lon={lon[x]}""")
    plt.xlabel('Time')
    plt.ylabel('Daily values')
    plt.legend(fontsize=10)

    xticks = t_axis[:]
    xticklabels = t_axis[:]
    ax.set_xticks(xticks[::140])
    ax.set_xticklabels(xticklabels[::140], rotation=90)
    plt.grid(True)
    
    plt.savefig('filter-10-90days.png')
        
    plt.grid(True) 

    ax.set_xticks(t_axis[0:1000:30])
    ax.set_xticklabels(t_axis[0:1000:30], rotation=90) 
    plt.xlim([t_axis[0], t_axis[1000]])   
    plt.savefig('filter-10-90days_zoom.png')
    
def plota_campo_2D(x,y,campo,xh,yh,
                cmap='bwr',niveis=range(-1,1,10),figname='teste.png',figtitle='Campo 2D'):

        import matplotlib.pyplot as plt
        import xarray as xr
        import cartopy.crs as ccrs
        import cartopy.feature as cfeature
        
        crs_latlon=ccrs.PlateCarree()
        
        fig = plt.figure(figsize=(20, 10))
        ax = plt.subplot(1, 1, 1, projection=crs_latlon)

        p=ax.contourf(x, y, campo, levels=niveis, cmap = cmap, transform=crs_latlon, zorder=3)
        ax.contour(x, y, campo, colors='k',  levels=niveis,transform=crs_latlon,zorder=3)
        ax.add_feature(cfeature.BORDERS, zorder=4)
        ax.add_feature(cfeature.COASTLINE, zorder=4)
        cbar = fig.colorbar(p,shrink=0.5)
        cbar.ax.tick_params(labelsize=16)

        ax.plot(xh,yh,'rX',markersize=15,label='fixed location', transform=crs_latlon,zorder=4)
        
        plt.legend()

        # Plot grid.
        gl = ax.gridlines(crs=crs_latlon,color="black", linestyle="dotted",draw_labels=True)
        gl.right_labels = None
        gl.top_labels = None      
        gl.xlabel_style = {'size': 15}
        gl.ylabel_style = {'size': 15}

        ax.set_title(figtitle, fontsize = 18)
        plt.savefig(figname)

if __name__ == '__main__':
    import numpy as np
    import matplotlib.pyplot as plt
    import xarray as xr
    from cftime import num2date


    main()
